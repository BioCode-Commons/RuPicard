//! `java.util.Date` in the default time zone: its text, and the instant that a text names.
//!
//! Zones, their offsets and names are those of Java 17 (`java_behavior::zone_names`), not of the
//! system. The system only tells which zone is the default. It is asked for every date, so a
//! changed setting counts at once.
use java_behavior::zone_names;
use std::{
    env, fs,
    path::{Component, Path, PathBuf},
    sync::{Mutex, PoisonError},
    time::{SystemTime, UNIX_EPOCH},
};

const ZONES: &str = "/usr/share/zoneinfo";
const DAY: i64 = 86400;
/// The first year whose dates Java reads by the Gregorian calendar and not by the Julian one, and
/// the first day that it prints by the Gregorian one, 15 October 1582. Both were observed.
const GREGORIAN_YEAR: i64 = 1582;
const GREGORIAN_DAY: i64 = -141_427;

pub fn now_string() -> String {
    to_string(SystemTime::now())
}

/// `new Date(time).toString()`.
pub fn to_string(time: SystemTime) -> String {
    millis_to_string(seconds(time) * 1000)
}
fn seconds(time: SystemTime) -> i64 {
    match time.duration_since(UNIX_EPOCH) {
        Ok(d) => d.as_secs() as i64,
        Err(e) => -(e.duration().as_secs() as i64) - i64::from(e.duration().subsec_nanos() != 0),
    }
}
fn now_seconds() -> i64 {
    seconds(SystemTime::now())
}

/// `new Date(millis).toString()`.
pub fn millis_to_string(millis: i64) -> String {
    let id = default_zone();
    let (offset, daylight) = offset_at(&id, millis);
    let zone = name_in(&id, daylight);
    let local = millis.div_euclid(1000) + offset;
    let (days, time) = (local.div_euclid(DAY), local.rem_euclid(DAY));
    let (year, month, day) = calendar(days);
    let weekday = &"SunMonTueWedThuFriSat"[(days + 4).rem_euclid(7) as usize * 3..][..3];
    let month = &"JanFebMarAprMayJunJulAugSepOctNovDec"[month * 3..][..3];
    let (hour, minute, second) = (time / 3600, time / 60 % 60, time % 60);
    format!("{weekday} {month} {day:02} {hour:02}:{minute:02}:{second:02} {zone} {year}")
}

/// The seconds east of UTC in a zone of Java, and whether it is daylight saving time.
///
/// The table of zones has the years 1900 to 2100. Outside of them Java 17 does the following
/// (observed for 632 zones, 40 instants before and 400 after): before 1900 a zone has its
/// present standard offset. After 2100 a zone that changes every year goes on by the same rule,
/// so it has the offset of a year in the table with the same calendar; any other keeps its last
/// offset. Asia/Gaza and Asia/Hebron have no simple rule and differ on some days after 2100.
fn offset_at(zone: &str, millis: i64) -> (i64, bool) {
    const START: i64 = -2_208_988_800;
    const END: i64 = 4_133_980_799;
    let known = |second: i64| {
        let (offset, daylight) = zone_names::offset_at(zone, second * 1000).unwrap_or_default();
        (i64::from(offset / 1000), daylight)
    };
    let second = millis.div_euclid(1000);
    let months = (0..12).map(|month| known(END - month * 30 * DAY));
    if second < START {
        let standard = months.into_iter().find(|(_, daylight)| !daylight);
        return standard.unwrap_or((0, false));
    }
    if second <= END {
        return known(second);
    }
    let last = known(END);
    if months.into_iter().all(|state| state == last) {
        return last;
    }
    let year = calendar((second + last.0).div_euclid(DAY)).0;
    let january = |year| january(year, false);
    let shape = |year| (january(year).rem_euclid(7), lengths(year, false));
    let same = (2072..2100)
        .rev()
        .find(|&other| shape(other) == shape(year));
    let same = same.expect("28 years have all calendars");
    known(second - (january(year) - january(same)) * DAY)
}

/// The instant of `new java.util.Date(text)` in milliseconds, or None where
/// that constructor throws. Written from the public description of
/// `Date.parse` and compared with Temurin 17 for dates since the year 100.
pub fn parse(text: &str) -> Option<i64> {
    let fields = Fields::scan(text)?;
    let mut year = fields.year?;
    if year < 100 {
        // Two digits select a year within 80 years before and 19 after today.
        let seconds = SystemTime::now().duration_since(UNIX_EPOCH).ok()?.as_secs() as i64;
        let first = calendar(seconds.div_euclid(DAY)).0 - 80;
        year += first.div_euclid(100) * 100;
        if year < first {
            year += 100;
        }
    }
    let month = fields.month?;
    // The year of the text decides, also if the month leads into another year.
    let julian = year < GREGORIAN_YEAR;
    let year = year + month.div_euclid(12);
    let days = january(year, julian)
        + lengths(year, julian)[..month.rem_euclid(12) as usize]
            .iter()
            .sum::<i64>()
        + fields.day?
        - 1;
    let clock = [fields.hour, fields.minute, fields.second].map(Option::unwrap_or_default);
    let local = days * DAY + clock[0] * 3600 + clock[1] * 60 + clock[2];
    let seconds = match fields.zone {
        Some(west) => local + west * 60,
        None => from_local(local),
    };
    Some(seconds * 1000)
}

/// The instant at which a clock in the default time zone shows `local`. Both count seconds, the
/// second as if the zone were UTC.
pub fn from_local(local: i64) -> i64 {
    let zone = default_zone();
    let offset = |t: i64| offset_at(&zone, t * 1000).0;
    // The later instant wins around a transition: a repeated hour is
    // standard time, and a skipped one moves forward.
    let instants = [local - DAY, local + DAY].map(|t| local - offset(t));
    let exact = instants.into_iter().filter(|&t| t + offset(t) == local);
    exact.max().unwrap_or(instants[0].max(instants[1]))
}

/// The local offset east of UTC in seconds.
pub fn offset_seconds(millis: i64) -> i32 {
    offset_at(&default_zone(), millis).0 as i32
}

/// The short name of the default time zone for daylight or standard time, such as `EDT` and `EST`.
pub fn zone_short_name(daylight: bool) -> &'static str {
    name_in(&default_zone(), daylight)
}
fn name_in(zone: &str, daylight: bool) -> &'static str {
    zone_names::abbreviation(zone, daylight).unwrap_or("GMT")
}

#[derive(Default)]
struct Fields {
    year: Option<i64>,
    /// January is 0.
    month: Option<i64>,
    day: Option<i64>,
    hour: Option<i64>,
    minute: Option<i64>,
    second: Option<i64>,
    /// Minutes west of UTC.
    zone: Option<i64>,
}

impl Fields {
    fn scan(text: &str) -> Option<Self> {
        let mut fields = Self::default();
        let mut rest = text;
        let mut sign = None;
        while let Some(c) = rest.chars().next() {
            let tail = &rest[c.len_utf8()..];
            match c {
                '(' => {
                    // Nested comments are ignored, also when left open.
                    let mut depth = 1;
                    let end = tail.find(|c| {
                        depth += i32::from(c == '(') - i32::from(c == ')');
                        depth == 0
                    });
                    rest = end.map_or("", |i| &tail[i + 1..]);
                }
                '\0'..=' ' | ',' => rest = tail,
                '+' | '-' | '/' | ':' => {
                    sign = Some(c);
                    rest = tail;
                }
                '0'..='9' => {
                    let end = rest
                        .find(|c: char| !c.is_ascii_digit())
                        .unwrap_or(rest.len());
                    let number = i64::from(rest[..end].parse::<i32>().ok()?);
                    rest = &rest[end..];
                    fields.number(number, sign.take(), rest.chars().next())?;
                }
                'a'..='z' | 'A'..='Z' => {
                    let end = rest
                        .find(|c: char| !c.is_ascii_alphabetic())
                        .unwrap_or(rest.len());
                    fields.word(&rest[..end].to_ascii_uppercase())?;
                    rest = &rest[end..];
                    sign = None;
                }
                _ => return None,
            }
        }
        Some(fields)
    }

    fn number(&mut self, n: i64, sign: Option<char>, next: Option<char>) -> Option<()> {
        let blank = next.is_none_or(|c| c <= ' ' || c == ',');
        let slot = if sign == Some('+') || (sign == Some('-') && self.year.is_some()) {
            if self.zone.is_some_and(|z| z != 0) {
                return None;
            }
            let minutes = if n < 24 {
                n * 60
            } else {
                n % 100 + n / 100 * 60
            };
            self.zone = Some(if sign == Some('+') { -minutes } else { minutes });
            return Some(());
        } else if n >= 70 {
            if self.year.is_some() || !(blank || next == Some('/')) {
                return None;
            }
            &mut self.year
        } else if next == Some(':') {
            if self.hour.is_none() {
                &mut self.hour
            } else {
                &mut self.minute
            }
        } else if next == Some('/') {
            if self.month.is_none() {
                self.month = Some(n - 1).filter(|m| *m >= 0);
                return self.month.map(|_| ());
            }
            &mut self.day
        } else if !blank && next != Some('-') {
            return None;
        } else if self.hour.is_some() && self.minute.is_none() {
            &mut self.minute
        } else if self.minute.is_some() && self.second.is_none() {
            &mut self.second
        } else if self.day.is_none() {
            &mut self.day
        } else if self.month.is_some() {
            &mut self.year
        } else {
            return None;
        };
        slot.is_none().then(|| *slot = Some(n))
    }

    fn word(&mut self, word: &str) -> Option<()> {
        const DAY_NAMES: [&str; 7] = [
            "SUNDAY",
            "MONDAY",
            "TUESDAY",
            "WEDNESDAY",
            "THURSDAY",
            "FRIDAY",
            "SATURDAY",
        ];
        const MONTH_NAMES: [&str; 12] = [
            "JANUARY",
            "FEBRUARY",
            "MARCH",
            "APRIL",
            "MAY",
            "JUNE",
            "JULY",
            "AUGUST",
            "SEPTEMBER",
            "OCTOBER",
            "NOVEMBER",
            "DECEMBER",
        ];
        const ZONE_NAMES: [(&str, i64); 11] = [
            ("GMT", 0),
            ("UT", 0),
            ("UTC", 0),
            ("EST", 5),
            ("EDT", 4),
            ("CST", 6),
            ("CDT", 5),
            ("MST", 7),
            ("MDT", 6),
            ("PST", 8),
            ("PDT", 7),
        ];
        if word.len() < 2 {
            return None;
        }
        // Of several names with this prefix, the last one counts.
        let prefix = |name: &&str| name.starts_with(word);
        if let Some((_, hours)) = ZONE_NAMES.iter().rev().find(|(name, _)| prefix(name)) {
            self.zone = Some(hours * 60);
        } else if let Some(month) = MONTH_NAMES.iter().rposition(&prefix) {
            if self.month.is_some() {
                return None;
            }
            self.month = Some(month as i64);
        } else if DAY_NAMES.iter().any(prefix) {
        } else if word == "AM" || word == "PM" {
            let hour = self.hour.filter(|h| (1..=12).contains(h))?;
            self.hour = Some(hour % 12 + if word == "PM" { 12 } else { 0 });
        } else {
            return None;
        }
        Some(())
    }
}

// January 1 in days since 1970-01-01. A Gregorian cycle is 146097 days.
fn january(year: i64, julian: bool) -> i64 {
    let n = year - 1;
    let skipped = if julian {
        2
    } else {
        n.div_euclid(100) - n.div_euclid(400)
    };
    365 * n + n.div_euclid(4) - skipped - 719162
}
fn lengths(y: i64, julian: bool) -> [i64; 12] {
    let leap = y % 4 == 0 && (julian || y % 100 != 0 || y % 400 == 0);
    let february = 28 + i64::from(leap);
    [31, february, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
}
fn calendar(days: i64) -> (i64, usize, i64) {
    let julian = days < GREGORIAN_DAY;
    let mut year = 1970 + (days * 400).div_euclid(146097);
    while january(year, julian) > days {
        year -= 1;
    }
    while january(year + 1, julian) <= days {
        year += 1;
    }
    let mut d = days - january(year, julian);
    let mut month = 0;
    let lengths = lengths(year, julian);
    while d >= lengths[month] {
        d -= lengths[month];
        month += 1;
    }
    (year, month, d + 1)
}

// Counts are untrusted. Slice every table with checked offsets; never allocate
// using counts from the file.
fn take<'a>(bytes: &mut &'a [u8], count: usize, width: usize) -> Option<&'a [u8]> {
    let (used, rest) = bytes.split_at_checked(count.checked_mul(width)?)?;
    *bytes = rest;
    Some(used)
}
/// The seconds east of UTC in a file of the zone database (RFC 8536).
fn tzif(mut data: &[u8], instant: i64) -> Option<i32> {
    for width in [4, 8] {
        let header = take(&mut data, 1, 44)?;
        if &header[..4] != b"TZif" {
            return None;
        }
        let mut counts = [0usize; 6];
        for (count, bytes) in counts.iter_mut().zip(header[20..].as_chunks::<4>().0) {
            *count = u32::from_be_bytes(*bytes) as usize;
        }
        let [utc, standard, leaps, n, k, chars] = counts;
        let times = take(&mut data, n, width)?;
        let indices = take(&mut data, n, 1)?;
        let types = take(&mut data, k, 6)?;
        take(&mut data, chars, 1)?;
        take(&mut data, leaps, width + 4)?;
        take(&mut data, standard, 1)?;
        take(&mut data, utc, 1)?;
        if width == 4 && matches!(header[4], b'2'..=b'4') {
            continue;
        }
        let at = |i: usize| -> Option<i64> {
            let raw = times.get(i * width..(i + 1) * width)?;
            Some(if width == 4 {
                i64::from(i32::from_be_bytes(raw.try_into().ok()?))
            } else {
                i64::from_be_bytes(raw.try_into().ok()?)
            })
        };
        if width == 8
            && (n == 0 || instant > at(n - 1)?)
            && let Some(rule) = std::str::from_utf8(data)
                .ok()
                .and_then(|s| posix(s.trim(), instant))
        {
            return Some(rule);
        }
        let (mut lo, mut hi) = (0, n);
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if at(mid)? <= instant {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        let idx = if lo == 0 { 0 } else { indices[lo - 1] as usize };
        let kind = types.get(idx * 6..idx * 6 + 6)?;
        return Some(i32::from_be_bytes(kind[..4].try_into().ok()?));
    }
    None
}

fn skip_name(text: &mut &str) -> Option<()> {
    if let Some(quoted) = text.strip_prefix('<') {
        *text = quoted.split_once('>')?.1;
        return Some(());
    }
    let length = text.bytes().take_while(u8::is_ascii_alphabetic).count();
    if length < 3 {
        return None;
    }
    *text = &text[length..];
    Some(())
}

fn clock(s: &mut &str) -> Option<i32> {
    let length = s
        .bytes()
        .take_while(|b| b.is_ascii_digit() || matches!(*b, b'+' | b'-' | b':'))
        .count();
    let (part, tail) = s.split_at(length);
    let mut numbers = part.trim_start_matches(['-', '+']).split(':');
    let h = numbers.next()?.parse::<u8>().ok()?;
    let m = numbers.next().unwrap_or("0").parse::<u8>().ok()?;
    let sec = numbers.next().unwrap_or("0").parse::<u8>().ok()?;
    if h > 167 || m > 59 || sec > 59 || numbers.next().is_some() {
        return None;
    }
    *s = tail;
    let seconds = i32::from(h) * 3600 + i32::from(m) * 60 + i32::from(sec);
    Some(if part.starts_with('-') {
        -seconds
    } else {
        seconds
    })
}

// TZif footers on Linux use Mmonth.week.weekday[/time]. Week 5 means
// the last occurrence. The transition time uses the offset in force before it.
fn transition(rule: &str, year: i64, before: i32) -> Option<i64> {
    let (date, mut time) = rule.split_once('/').unwrap_or((rule, "2"));
    let mut fields = date.strip_prefix('M')?.split('.');
    let month = fields.next()?.parse::<usize>().ok()?.checked_sub(1)?;
    let week = fields.next()?.parse::<u8>().ok()?;
    let weekday = fields.next()?.parse::<u8>().ok()?;
    if month >= 12 || !(1..=5).contains(&week) || weekday > 6 || fields.next().is_some() {
        return None;
    }
    let months = lengths(year, false);
    let first = january(year, false) + months[..month].iter().sum::<i64>();
    let mut d = (i64::from(weekday) - first - 4).rem_euclid(7) + 7 * i64::from(week - 1);
    if d >= months[month] {
        d -= 7;
    }
    let seconds = clock(&mut time)?;
    time.is_empty()
        .then_some((first + d) * DAY + i64::from(seconds - before))
}

/// The seconds east of UTC by a rule in the form that POSIX gives to `TZ`.
fn posix(mut text: &str, instant: i64) -> Option<i32> {
    skip_name(&mut text)?;
    let standard = -clock(&mut text)?;
    if text.is_empty() {
        return Some(standard);
    }
    skip_name(&mut text)?;
    let summer = if text.is_empty() || text.starts_with(',') {
        standard + 3600
    } else {
        -clock(&mut text)?
    };
    // POSIX leaves the rule open if it is missing. The C library takes that of the United States.
    let rule = if text.is_empty() {
        ",M3.2.0,M11.1.0"
    } else {
        text
    };
    let (a, b) = rule.strip_prefix(',')?.split_once(',')?;
    let year = calendar((instant + i64::from(standard)).div_euclid(DAY)).0;
    let start = transition(a, year, standard)?;
    let end = transition(b, year, summer)?;
    let daylight = if start < end {
        (start..end).contains(&instant)
    } else {
        !(end..start).contains(&instant)
    };
    Some(if daylight { summer } else { standard })
}

fn gmt(seconds: i32) -> String {
    if seconds == 0 {
        return "GMT".into();
    }
    let mins = seconds.unsigned_abs() / 60;
    format!(
        "GMT{}{:02}:{:02}",
        if seconds < 0 { '-' } else { '+' },
        mins / 60,
        mins % 60
    )
}

/// The file of the zone database that `TZ` names, by a path or by a name below its directory.
fn zone_file(id: &str) -> Option<PathBuf> {
    let path = Path::new(id);
    if path.is_absolute() {
        return Some(path.to_owned());
    }
    let mut parts = path.components();
    if !parts.all(|part| matches!(part, Component::Normal(_))) {
        return None;
    }
    Some(Path::new(ZONES).join(path)).filter(|file| file.is_file())
}

fn zone_name(path: &Path) -> Option<String> {
    let id = path.strip_prefix(ZONES).ok()?.to_str()?;
    Some(id.strip_prefix("posix/").unwrap_or(id).to_owned())
}
/// The zone that `/etc/localtime` describes: its name below the directory of all zones, or that of a
/// file there with the same content. Several names can have the same content; the first one that is
/// no link of the zone database wins, where Java takes the first of the directory.
fn zone_id(path: &Path, data: &[u8]) -> Option<String> {
    if let Some(id) = path.canonicalize().ok().as_deref().and_then(zone_name) {
        return Some(id);
    }
    // Reading all zones takes a few milliseconds, and every date asks.
    static COPIES: Mutex<Vec<(Vec<u8>, Option<String>)>> = Mutex::new(Vec::new());
    let mut copies = COPIES.lock().unwrap_or_else(PoisonError::into_inner);
    if let Some((_, id)) = copies.iter().find(|(copy, _)| copy == data) {
        return id.clone();
    }
    let id = same_zone(data);
    copies.push((data.to_owned(), id.clone()));
    id
}
fn same_zone(data: &[u8]) -> Option<String> {
    let mut same = Vec::new();
    let mut directories = vec![PathBuf::from(ZONES)];
    while let Some(directory) = directories.pop() {
        for entry in fs::read_dir(directory).ok()?.flatten() {
            let path = entry.path();
            let skipped = ["posix", "right", "localtime", "posixrules"];
            if skipped.iter().any(|name| entry.file_name() == *name) {
                continue;
            }
            let Ok(meta) = fs::metadata(&path) else {
                continue;
            };
            if meta.is_dir() {
                directories.push(path);
            } else if meta.len() == data.len() as u64
                && fs::read(&path).is_ok_and(|other| other == data)
            {
                same.extend(zone_name(&path));
            }
        }
    }
    let database = fs::read_to_string(Path::new(ZONES).join("tzdata.zi")).unwrap_or_default();
    let is_link = |id: &str| {
        let mut links = database.lines().filter(|line| line.starts_with("L "));
        links.any(|line| line.split_whitespace().nth(2) == Some(id))
    };
    same.sort_by_cached_key(|id| (is_link(id), !id.contains('/'), id.clone()));
    same.into_iter().next()
}

/// `TimeZone.getDefault().getID()`
fn default_zone() -> String {
    zone_at_start(env::var("TZ").ok().as_deref(), now_seconds())
}
fn zone_at_start(tz: Option<&str>, now: i64) -> String {
    const SYSTEM: &str = "/etc/localtime";
    let tz = tz.filter(|tz| !tz.is_empty());
    let read = |path: &Path| {
        let meta = fs::metadata(path).ok()?;
        if !meta.is_file() || meta.len() > 1_048_576 {
            return None;
        }
        fs::read(path).ok()
    };
    let system = || zone_id(Path::new(SYSTEM), &read(Path::new(SYSTEM))?);
    let wanted = match tz {
        Some(tz) => tz.to_owned(),
        None => system().unwrap_or_else(|| SYSTEM.to_owned()),
    };
    let id = wanted.trim_start_matches(':');
    let id = id.strip_prefix("posix/").unwrap_or(id);
    if zone_names::abbreviation(id, false).is_some() {
        return zone_names::default_zone_at(Some(id), None, None, now * 1000);
    }
    // A JVM turns a path or a POSIX rule into the fixed offset which holds when it starts, and
    // has no zone that is a day or more away.
    let offset = match zone_file(id) {
        Some(path) => read(&path).and_then(|data| tzif(&data, now)),
        None => posix(id, now),
    };
    offset
        .filter(|seconds| seconds.abs() < 86400)
        .map_or_else(|| "GMT".into(), gmt)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn parse_with_an_explicit_zone() {
        // Instants printed by Temurin 17.
        for (text, instant) in [
            ("Sun, 25 Dec 2011 10:11:12 GMT", 1324807872000),
            ("Sun, 25 Dec 2011 10:11:12 GMT+0430", 1324791672000),
            ("Sun, 25 Dec 2011 10:11:12 -0830", 1324838472000),
            ("Sun Dec 25 10:11:12 EST 2011", 1324825872000),
            (
                "12/25/2011 (a (nested) comment) 10:00 pm GMT",
                1324850400000,
            ),
            ("13/1/2000 GMT", 978307200000),
            ("31 Feb 2000 UT", 951955200000),
            ("12/31/1581 GMT", -12243312000000),
            ("1/1/1582 GMT", -12244089600000),
            ("4/7/100 23:15:24 GMT", -59003167476000),
        ] {
            assert_eq!(parse(text), Some(instant), "{text}");
        }
        for text in [
            "",
            "2011-12-25",
            "0/1/2000",
            "Dec 25",
            "25 Dec 2011 13:11 PM",
            "J 1 1970",
        ] {
            assert_eq!(parse(text), None, "{text}");
        }
    }
    #[test]
    fn calendar_rollover() {
        assert_eq!(calendar(-1), (1969, 11, 31));
        assert_eq!(calendar(11016), (2000, 1, 29));
        assert_eq!(calendar(january(2100, false) + 59), (2100, 2, 1));
        assert_eq!(calendar(GREGORIAN_DAY), (1582, 9, 15));
        assert_eq!(calendar(GREGORIAN_DAY - 1), (1582, 9, 4));
    }
    #[test]
    fn transitions() {
        let rule = "EST5EDT,M3.2.0,M11.1.0";
        assert_eq!(posix(rule, 1772953199), Some(-18000));
        assert_eq!(posix(rule, 1772953200), Some(-14400));
        let south = "AEST-10AEDT,M10.1.0,M4.1.0/3";
        assert_eq!(posix(south, 1768478400), Some(39600));
        assert_eq!(posix(south, 1784116800), Some(36000));
    }
    #[test]
    fn the_default_zone_is_known_or_a_fixed_offset() {
        for (tz, zone) in [
            ("Europe/Paris", "Europe/Paris"),
            (":posix/Asia/Kolkata", "Asia/Kolkata"),
            ("GMT+5", "GMT+05:00"),
            ("EST5EDT,M3.2.0,M11.1.0", "GMT-05:00"),
            ("XYZ-3:30", "GMT+03:30"),
            ("No/Such_Zone", "GMT"),
        ] {
            assert_eq!(zone_at_start(Some(tz), 1_767_225_600), zone, "{tz}");
        }
    }
    #[test]
    fn short_or_invalid_header() {
        assert!(tzif(b"TZif", 0).is_none());
        let mut broken = [255; 44];
        broken[..4].copy_from_slice(b"TZif");
        assert!(tzif(&broken, 0).is_none());
    }
}

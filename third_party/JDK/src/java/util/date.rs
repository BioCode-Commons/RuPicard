//! The English spelling produced by java.util.Date.toString for the system clock.
//!
//! Read the local TZif file directly. Date is used for report headers; rereading
//! the zone avoids retaining a stale offset or mutating process-wide TZ settings.
use std::{
    env, fs,
    path::{Component, Path, PathBuf},
    time::{SystemTime, UNIX_EPOCH},
};

const ZONES: &str = "/usr/share/zoneinfo";
const MONTHS: [&str; 12] = [
    "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
];
const DAYS: [&str; 7] = ["Sun", "Mon", "Tue", "Wed", "Thu", "Fri", "Sat"];
const DAY: i64 = 86400;

pub fn now_string() -> String {
    let instant = match SystemTime::now().duration_since(UNIX_EPOCH) {
        Ok(d) => d.as_secs() as i64,
        Err(e) => -(e.duration().as_secs() as i64) - i64::from(e.duration().subsec_nanos() != 0),
    };
    date_string(instant, env::var("TZ").ok().as_deref())
}

/// Java Date.toString for a supplied instant, using the same zone as now_string.
#[doc(hidden)]
pub fn date_string_at(millis: i64) -> String {
    date_string(millis.div_euclid(1000), env::var("TZ").ok().as_deref())
}

/// Offset east of UTC in effect at the requested instant, in seconds.
/// Look up the supplied instant so a predicted end time can cross a DST transition.
pub fn local_offset_seconds(instant: i64) -> i32 {
    local_zone(env::var("TZ").ok().as_deref(), instant)
        .map(|(offset, _)| offset)
        .unwrap_or(0)
}

fn date_string(instant: i64, tz: Option<&str>) -> String {
    let (offset, name) = local_zone(tz, instant).unwrap_or_else(|| (0, "GMT".to_owned()));
    let seconds = instant + i64::from(offset);
    let days = seconds.div_euclid(DAY);
    let time = seconds.rem_euclid(DAY);
    let (year, month, day) = date_calendar(days);
    let weekday = DAYS[(days + 4).rem_euclid(7) as usize];
    format!(
        "{weekday} {} {day:02} {:02}:{:02}:{:02} {name} {year}",
        MONTHS[month],
        time / 3600,
        time / 60 % 60,
        time % 60
    )
}

// Date.toString() applies the Julian calendar before 1582-10-15.
// Keep the Gregorian calendar for TZif rule extrapolation.
fn date_calendar(days: i64) -> (i64, usize, i64) {
    if days >= -141_427 {
        return calendar(days);
    }
    // Julian 0001-01-01 is 719164 days before the Unix epoch.
    let elapsed = days + 719_164;
    let cycle_day = elapsed.rem_euclid(1461);
    let year_in_cycle = (cycle_day / 365).min(3);
    let year = elapsed.div_euclid(1461) * 4 + year_in_cycle + 1;
    let mut day = cycle_day - year_in_cycle * 365;
    let mut months = lengths(year);
    months[1] = 28 + i64::from(year % 4 == 0);
    let mut month = 0;
    while day >= months[month] {
        day -= months[month];
        month += 1;
    }
    (year, month, day + 1)
}

// January 1 in days since 1970-01-01. A Gregorian cycle is 146097 days.
fn january(year: i64) -> i64 {
    let n = year - 1;
    365 * n + n.div_euclid(4) - n.div_euclid(100) + n.div_euclid(400) - 719162
}
fn lengths(y: i64) -> [i64; 12] {
    let leap = y % 4 == 0 && (y % 100 != 0 || y % 400 == 0);
    [
        31,
        28 + i64::from(leap),
        31,
        30,
        31,
        30,
        31,
        31,
        30,
        31,
        30,
        31,
    ]
}
fn calendar(days: i64) -> (i64, usize, i64) {
    let mut year = 1970 + (days * 400).div_euclid(146097);
    while january(year) > days {
        year -= 1;
    }
    while january(year + 1) <= days {
        year += 1;
    }
    let mut d = days - january(year);
    let mut month = 0;
    let lengths = lengths(year);
    while d >= lengths[month] {
        d -= lengths[month];
        month += 1;
    }
    (year, month, d + 1)
}

#[derive(Clone, Copy)]
struct Zone<'a> {
    seconds: i32,
    tag: &'a str,
    daylight: bool,
}

// Counts are untrusted. Slice every table with checked offsets; never allocate
// using counts from the file.
fn take<'a>(bytes: &mut &'a [u8], count: usize, width: usize) -> Option<&'a [u8]> {
    let (used, rest) = bytes.split_at_checked(count.checked_mul(width)?)?;
    *bytes = rest;
    Some(used)
}
fn tzif(mut data: &[u8], instant: i64) -> Option<Zone<'_>> {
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
        let names = take(&mut data, chars, 1)?;
        take(&mut data, leaps, width + 4)?;
        take(&mut data, standard, 1)?;
        take(&mut data, utc, 1)?;
        if width == 4 && matches!(header[4], b'2'..=b'4') {
            continue;
        }
        // The JDK zone tables begin in 1900. Earlier timestamps use
        // the zone's standard offset, which can differ from local mean time.
        if width == 8
            && instant < -2_208_988_800
            && let Ok(footer) = std::str::from_utf8(data)
        {
            // The JDK treats the smaller offset as standard time in
            // negative-DST zones too, including Europe/Dublin.
            let mut text = footer.trim();
            if let Some(tag) = name(&mut text)
                && let Some(offset) = clock(&mut text)
            {
                let mut standard = Zone {
                    seconds: -offset,
                    tag,
                    daylight: false,
                };
                if !text.is_empty() {
                    for sample in [0, 182 * DAY] {
                        if let Some(zone) = posix(footer.trim(), sample)
                            && zone.seconds < standard.seconds
                        {
                            standard = Zone {
                                daylight: false,
                                ..zone
                            };
                        }
                    }
                }
                return Some(standard);
            }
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
        let raw = names.get(kind[5] as usize..)?;
        let end = raw.iter().position(|b| *b == 0)?;
        return Some(Zone {
            seconds: i32::from_be_bytes(kind[..4].try_into().ok()?),
            daylight: kind[4] != 0,
            tag: std::str::from_utf8(&raw[..end]).ok()?,
        });
    }
    None
}

fn name<'a>(text: &mut &'a str) -> Option<&'a str> {
    if let Some(quoted) = text.strip_prefix('<') {
        let (name, tail) = quoted.split_once('>')?;
        *text = tail;
        return Some(name);
    }
    let length = text.bytes().take_while(u8::is_ascii_alphabetic).count();
    if length < 3 {
        return None;
    }
    let (name, tail) = text.split_at(length);
    *text = tail;
    Some(name)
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
    let months = lengths(year);
    let first = january(year) + months[..month].iter().sum::<i64>();
    let mut d = (i64::from(weekday) - first - 4).rem_euclid(7) + 7 * i64::from(week - 1);
    if d >= months[month] {
        d -= 7;
    }
    let seconds = clock(&mut time)?;
    time.is_empty()
        .then_some((first + d) * DAY + i64::from(seconds - before))
}

fn posix(mut text: &str, instant: i64) -> Option<Zone<'_>> {
    let standard = Zone {
        tag: name(&mut text)?,
        seconds: -clock(&mut text)?,
        daylight: false,
    };
    if text.is_empty() {
        return Some(standard);
    }
    let tag = name(&mut text)?;
    let seconds = if text.starts_with(',') {
        standard.seconds + 3600
    } else {
        -clock(&mut text)?
    };
    let (a, b) = text.strip_prefix(',')?.split_once(',')?;
    let year = calendar((instant + i64::from(standard.seconds)).div_euclid(DAY)).0;
    let start = transition(a, year, standard.seconds)?;
    let end = transition(b, year, seconds)?;
    let daylight = if start < end {
        (start..end).contains(&instant)
    } else {
        !(end..start).contains(&instant)
    };
    Some(if daylight {
        Zone {
            tag,
            seconds,
            daylight,
        }
    } else {
        standard
    })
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

fn zone_path(id: &str) -> Option<PathBuf> {
    if id.is_empty() {
        return Some("/etc/localtime".into());
    }
    let id = match id {
        "PST" => "America/Los_Angeles",
        "CST" => "America/Chicago",
        "EST" => "America/Panama",
        "MST" => "America/Phoenix",
        "HST" => "Pacific/Honolulu",
        "IST" => "Asia/Kolkata",
        "JST" => "Asia/Tokyo",
        "ACT" => "Australia/Darwin",
        "AET" => "Australia/Sydney",
        _ => id,
    };
    let path = Path::new(id);
    if path.is_absolute() {
        return Some(path.to_owned());
    }
    if !path
        .components()
        .all(|part| matches!(part, Component::Normal(_)))
    {
        return None;
    }
    let root = Path::new(ZONES);
    let file = root.join(path);
    if file.is_file() {
        return Some(file);
    }
    // Some distributions omit compatibility symlinks but retain Link entries.
    let aliases = fs::read_to_string(root.join("tzdata.zi")).ok()?;
    aliases
        .lines()
        .filter(|line| line.starts_with("L "))
        .find_map(|line| {
            let mut fields = line.split_whitespace().skip(1);
            let target = fields.next()?;
            (fields.next()? == id).then(|| root.join(target))
        })
}

fn local_zone(tz: Option<&str>, instant: i64) -> Option<(i32, String)> {
    let id = tz.unwrap_or("").trim_start_matches(':');
    if let Some(mut offset) = id.strip_prefix("GMT").filter(|s| s.starts_with(['+', '-'])) {
        let value = if !offset.contains(':') && offset.len() >= 4 {
            let (hours, minutes) = offset.split_at_checked(offset.len() - 2)?;
            format!("{hours}:{minutes}")
        } else {
            offset.to_owned()
        };
        offset = &value;
        let seconds = clock(&mut offset)?;
        if seconds.abs() < 86400 && offset.is_empty() {
            return Some((
                seconds,
                if seconds == 0 {
                    "GMT+00:00".into()
                } else {
                    gmt(seconds)
                },
            ));
        }
    }
    let Some(path) = zone_path(id) else {
        let z = posix(id, instant)?;
        return Some((z.seconds, gmt(z.seconds)));
    };
    let meta = fs::metadata(&path).ok()?;
    if !meta.is_file() || meta.len() > 1_048_576 {
        return None;
    }
    let data = fs::read(&path).ok()?;
    let canonical = path.canonicalize().unwrap_or(path);
    let key = canonical
        .strip_prefix(ZONES)
        .ok()
        .and_then(Path::to_str)
        .unwrap_or(id);
    let zone = pinned_zone(key, instant, tzif(&data, instant)?);
    let label = if id.starts_with('/') {
        gmt(zone.seconds)
    } else if id == "Pacific/Johnston" {
        // This alias shares Honolulu's data, but has its own English label.
        "HAST".to_owned()
    } else {
        short_name(key, zone)
    };
    Some((zone.seconds, label))
}

// The pinned JDK carries 2026f; the Sphere image carries 2026c. Apply only
// these changed civil-time rules to that release, leaving other systems alone.
fn pinned_zone<'a>(id: &str, instant: i64, zone: Zone<'a>) -> Zone<'a> {
    // The same release moved Dublin's fall 1925 change from October 4
    // to September 20, both at 02:00 UTC. Preserve other zone releases.
    if id == "Europe/Dublin"
        && (-1_397_426_400..-1_396_216_800).contains(&instant)
        && fs::read_to_string(Path::new(ZONES).join("tzdata.zi"))
            .is_ok_and(|data| data.starts_with("# version 2026c\n"))
    {
        return Zone {
            seconds: 0,
            tag: "GMT",
            daylight: false,
        };
    }
    let updated = match id {
        // These Canadian zones kept the spring offset as standard time at
        // the former November 2026 fallback (first Sunday, 02:00 local).
        "America/Winnipeg" | "America/Rainy_River" => Zone {
            seconds: -5 * 3600,
            tag: "CST",
            daylight: false,
        },
        "America/Inuvik" => Zone {
            seconds: -6 * 3600,
            tag: "MST",
            daylight: false,
        },
        // Cuba retained daylight time through the 2026-27 winter.
        "America/Havana" => Zone {
            seconds: -4 * 3600,
            tag: "CDT",
            daylight: true,
        },
        _ => return zone,
    };
    let fall = if updated.daylight {
        "M11.1.0/1"
    } else {
        "M11.1.0"
    };
    if transition(fall, 2026, updated.seconds).is_none_or(|t| instant < t)
        || (updated.daylight
            && transition("M3.2.0/0", 2027, -5 * 3600).is_none_or(|t| instant >= t))
    {
        return zone;
    }
    if fs::read_to_string(Path::new(ZONES).join("tzdata.zi"))
        .is_ok_and(|data| data.starts_with("# version 2026c\n"))
    {
        updated
    } else {
        zone
    }
}

// Modern zoneinfo often labels local time as a number (e.g. "+0545").
// Date uses the English short display name, and a GMT offset if unnamed.
fn short_name(id: &str, z: Zone<'_>) -> String {
    let pair = |standard, summer| if z.daylight { summer } else { standard };
    let tag = match id {
        "Europe/London" => pair("GMT", "BST"),
        "Europe/Dublin" if z.tag == "DMT" => "GMT",
        "Europe/Dublin" if z.tag == "BST" => "IST",
        "America/Los_Angeles" => pair("PST", "PDT"),
        "America/New_York" => pair("EST", "EDT"),
        "Pacific/Honolulu" => pair("HST", "HDT"),
        "Europe/Paris" => pair("CET", "CEST"),
        "Asia/Kolkata" => pair("IST", "IDT"),
        "Asia/Shanghai" => pair("CST", "CDT"),
        "Pacific/Auckland" => pair("NZST", "NZDT"),
        "Asia/Kathmandu" => "NPT",
        "Asia/Colombo" => "IST",
        "Asia/Singapore" => "SGT",
        "Asia/Dubai" | "Asia/Muscat" => "GST",
        "Asia/Aden" | "Asia/Baghdad" | "Asia/Bahrain" | "Asia/Kuwait" | "Asia/Qatar"
        | "Asia/Riyadh" => "AST",
        "Asia/Amman" | "Asia/Damascus" => "EET",
        "Asia/Istanbul" | "Europe/Istanbul" => "TRT",
        "Asia/Tehran" => pair("IRST", "IRDT"),
        "Asia/Yerevan" => "AMT",
        "Asia/Baku" => "AZT",
        "Asia/Tbilisi" => "GET",
        "Asia/Kabul" => "AFT",
        "Asia/Almaty" => "ALMT",
        "Asia/Aqtau" | "Asia/Aqtobe" => "AQTT",
        "Asia/Oral" => "ORAT",
        "Asia/Qostanay" => "QOST",
        "Asia/Qyzylorda" => "QYZT",
        "Asia/Dushanbe" => "TJT",
        "Asia/Ashgabat" => "TMT",
        "Asia/Samarkand" | "Asia/Tashkent" => "UZT",
        "Asia/Yekaterinburg" => "YEKT",
        "Asia/Dhaka" => "BDT",
        "Asia/Thimphu" => "BTT",
        "Asia/Bishkek" => "KGT",
        "Asia/Omsk" => "OMST",
        "Asia/Kashgar" | "Asia/Urumqi" => "XJT",
        "Asia/Yangon" => "MMT",
        "Asia/Hovd" => "HOVT",
        "Asia/Bangkok" | "Asia/Ho_Chi_Minh" | "Asia/Phnom_Penh" | "Asia/Vientiane" => "ICT",
        "Asia/Krasnoyarsk" | "Asia/Novokuznetsk" => "KRAT",
        "Asia/Novosibirsk" => "NOVT",
        "Asia/Brunei" => "BNT",
        "Asia/Irkutsk" => "IRKT",
        "Asia/Kuala_Lumpur" | "Asia/Kuching" => "MYT",
        "Asia/Ulaanbaatar" => "ULAT",
        "Asia/Dili" => "TLT",
        "Asia/Chita" | "Asia/Khandyga" | "Asia/Yakutsk" => "YAKT",
        "Asia/Ust-Nera" | "Asia/Vladivostok" => "VLAT",
        "Asia/Magadan" => "MAGT",
        "Asia/Sakhalin" => "SAKT",
        "Asia/Srednekolymsk" => "SRET",
        "Asia/Anadyr" => "ANAT",
        "Asia/Kamchatka" => "PETT",
        "Europe/Minsk" => "MSK",
        "Europe/Samara" => "SAMT",
        "Australia/Eucla" => "ACWST",
        "Australia/Lord_Howe" => pair("LHST", "LHDT"),
        "Pacific/Palau" => "PWT",
        "Pacific/Chuuk" | "Pacific/Yap" => "CHUT",
        "Pacific/Port_Moresby" => "PGT",
        "Pacific/Bougainville" => "BST",
        "Pacific/Kosrae" => "KOST",
        "Pacific/Noumea" => "NCT",
        "Pacific/Norfolk" => pair("NFT", "NFST"),
        "Pacific/Pohnpei" => "PONT",
        "Pacific/Guadalcanal" => "SBT",
        "Pacific/Efate" => "VUT",
        "Pacific/Fiji" => "FJT",
        "Pacific/Tarawa" => "GILT",
        "Pacific/Kwajalein" | "Pacific/Majuro" => "MHT",
        "Pacific/Nauru" => "NRT",
        "Pacific/Funafuti" => "TVT",
        "Pacific/Wake" => "WAKT",
        "Pacific/Wallis" => "WFT",
        "Pacific/Chatham" => pair("CHAST", "CHADT"),
        "Pacific/Fakaofo" => "TKT",
        "Pacific/Tongatapu" => "TOT",
        "Pacific/Apia" => "WSST",
        "Pacific/Kiritimati" => "LINT",
        "Pacific/Easter" => pair("EAST", "EASST"),
        "Pacific/Galapagos" => "GALT",
        "Pacific/Pitcairn" => "PST",
        "Pacific/Gambier" => "GAMT",
        "Pacific/Marquesas" => "MART",
        "Pacific/Rarotonga" => "CKT",
        "Pacific/Tahiti" => "TAHT",
        "Pacific/Niue" => "NUT",
        "America/Adak" | "America/Atka" => pair("HAST", "HADT"),
        "America/Scoresbysund" => pair("EGT", "EGST"),
        "America/Nuuk" => pair("WGT", "WGST"),
        "America/Noronha" => "FNT",
        "America/Miquelon" => pair("PMST", "PMDT"),
        id if id.starts_with("America/Argentina/") => "ART",
        "America/Araguaina" | "America/Bahia" | "America/Belem" | "America/Fortaleza"
        | "America/Maceio" | "America/Recife" | "America/Santarem" | "America/Sao_Paulo" => {
            pair("BRT", "BRST")
        }
        "America/Santiago" => pair("CLT", "CLST"),
        "America/Cayenne" => "GFT",
        "America/Asuncion" => "PYT",
        "America/Paramaribo" => "SRT",
        "America/Montevideo" => "UYT",
        "America/Boa_Vista"
        | "America/Campo_Grande"
        | "America/Cuiaba"
        | "America/Manaus"
        | "America/Porto_Velho" => "AMT",
        "America/La_Paz" => "BOT",
        "America/Guyana" => "GYT",
        "America/Caracas" => "VET",
        "America/Eirunepe" | "America/Porto_Acre" | "America/Rio_Branco" => "ACT",
        "America/Bogota" => "COT",
        "America/Guayaquil" => "ECT",
        "America/Lima" => "PET",
        "America/Vancouver" => pair("PST", "PDT"),
        "America/Edmonton" | "America/Inuvik" | "America/Yellowknife" => pair("MST", "MDT"),
        "America/Winnipeg" | "America/Rainy_River" => pair("CST", "CDT"),
        "Atlantic/Azores" => pair("AZOT", "AZOST"),
        "Atlantic/Cape_Verde" => "CVT",
        "Atlantic/South_Georgia" => "GST",
        "Atlantic/Stanley" => "FKT",
        "Africa/Casablanca" | "Africa/El_Aaiun" => {
            if z.seconds == 0 {
                "WET"
            } else {
                "WEST"
            }
        }
        "Africa/Windhoek" => "WAT",
        "Antarctica/Troll" => pair("GMT", "CEST"),
        "Antarctica/Syowa" => "SYOT",
        "Antarctica/Mawson" => "MAWT",
        "Antarctica/Vostok" => "VOST",
        "Antarctica/Davis" => "DAVT",
        "Antarctica/Casey" => "AWST",
        "Antarctica/DumontDUrville" => "DDUT",
        "Antarctica/Palmer" => "CLT",
        "Antarctica/Rothera" => "ROTT",
        "Indian/Mauritius" => "MUT",
        "Indian/Reunion" => "RET",
        "Indian/Mahe" => "SCT",
        "Indian/Maldives" => "MVT",
        "Indian/Kerguelen" => "TFT",
        "Indian/Chagos" => "IOT",
        "Indian/Cocos" => "CCT",
        "Indian/Christmas" => "CXT",
        _ if z.tag.starts_with(['+', '-']) => return gmt(z.seconds),
        _ => z.tag,
    };
    tag.to_owned()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn calendar_rollover() {
        assert_eq!(calendar(-1), (1969, 11, 31));
        assert_eq!(calendar(11016), (2000, 1, 29));
        assert_eq!(calendar(january(2100) + 59), (2100, 2, 1));
    }
    #[test]
    fn transitions() {
        let rule = "EST5EDT,M3.2.0,M11.1.0";
        assert_eq!(posix(rule, 1772953199).unwrap().seconds, -18000);
        assert_eq!(posix(rule, 1772953200).unwrap().seconds, -14400);
        let south = "AEST-10AEDT,M10.1.0,M4.1.0/3";
        assert_eq!(posix(south, 1768478400).unwrap().seconds, 39600);
        assert_eq!(posix(south, 1784116800).unwrap().seconds, 36000);
    }
    #[test]
    fn short_or_invalid_header() {
        assert!(tzif(b"TZif", 0).is_none());
        let mut broken = [255; 44];
        broken[..4].copy_from_slice(b"TZif");
        assert!(tzif(&broken, 0).is_none());
    }
}

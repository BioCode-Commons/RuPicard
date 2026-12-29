//! Port of picard/sam/markduplicates/util/AbstractOpticalDuplicateFinderCommandLineProgram.java (owner: T15).
#![allow(non_snake_case)]
use super::optical_duplicate_finder::OpticalDuplicateFinder;
use crate::picard::sam::util::read_name_parser::ReadNameParser;

#[derive(Clone, Debug)]
pub struct AbstractOpticalDuplicateFinderCommandLineProgram {
    pub READ_NAME_REGEX: Option<String>,
    pub OPTICAL_DUPLICATE_PIXEL_DISTANCE: i32,
    pub MAX_OPTICAL_DUPLICATE_SET_SIZE: i64,
    pub opticalDuplicateFinder: Option<OpticalDuplicateFinder>,
}

impl Default for AbstractOpticalDuplicateFinderCommandLineProgram {
    fn default() -> Self {
        Self {
            READ_NAME_REGEX: Some(ReadNameParser::DEFAULT_READ_NAME_REGEX.to_owned()),
            OPTICAL_DUPLICATE_PIXEL_DISTANCE:
                OpticalDuplicateFinder::DEFAULT_OPTICAL_DUPLICATE_DISTANCE,
            MAX_OPTICAL_DUPLICATE_SET_SIZE: OpticalDuplicateFinder::DEFAULT_MAX_DUPLICATE_SET_SIZE,
            opticalDuplicateFinder: None,
        }
    }
}
impl AbstractOpticalDuplicateFinderCommandLineProgram {
    /// Shared by commands that bind these arguments directly in the CLI.
    #[doc(hidden)]
    pub fn command_line_finder(
        regex: Option<&str>,
        distance: i32,
        max: i64,
    ) -> OpticalDuplicateFinder {
        let mut finder = OpticalDuplicateFinder::with_limit(regex, distance, max, true);
        finder.parser.warning_source = stringify!(AbstractOpticalDuplicateFinderCommandLineProgram);
        finder
    }

    pub fn setupOpticalDuplicateFinder(&mut self) {
        // Validation may be called again with new settings. It also
        // replaces any cached coordinates from the previous parser.
        self.opticalDuplicateFinder = Some(Self::command_line_finder(
            self.READ_NAME_REGEX.as_deref(),
            self.OPTICAL_DUPLICATE_PIXEL_DISTANCE,
            self.MAX_OPTICAL_DUPLICATE_SET_SIZE,
        ));
    }
    pub fn customCommandLineValidation(&mut self) -> Option<Vec<String>> {
        self.setupOpticalDuplicateFinder();
        // The superclass returns null, including for a disabled regex.
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::sam::markduplicates::util::read_ends::ReadEnds;
    #[test]
    fn validation_rebuilds_the_finder() {
        let mut opt = AbstractOpticalDuplicateFinderCommandLineProgram::default();
        assert!(opt.opticalDuplicateFinder.is_none());
        opt.setupOpticalDuplicateFinder();
        let finder = opt.opticalDuplicateFinder.as_ref().unwrap();
        assert_eq!(finder.optical_duplicate_pixel_distance, 100);
        let mut end = ReadEnds::default();
        assert!(
            opt.opticalDuplicateFinder
                .as_mut()
                .unwrap()
                .parser
                .addLocationInformation("a:1:123:13:14", &mut end)
                .unwrap()
        );
        opt.OPTICAL_DUPLICATE_PIXEL_DISTANCE = -1;
        opt.READ_NAME_REGEX = None;
        assert!(opt.customCommandLineValidation().is_none());
        let finder = opt.opticalDuplicateFinder.as_mut().unwrap();
        assert_eq!(finder.optical_duplicate_pixel_distance, -1);
        assert!(
            !finder
                .parser
                .addLocationInformation("a:1:123:13:14", &mut end)
                .unwrap()
        );
    }
}

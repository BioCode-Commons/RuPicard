//! Port of `picard/cmdline/argumentcollections/RequiredOutputArgumentCollection.java`
//! (owner: S0C).

#[derive(Default)]
pub struct RequiredOutputArgumentCollection<'a> {
    pub output: Option<&'a str>,
}
#[allow(non_snake_case)]
impl<'a> RequiredOutputArgumentCollection<'a> {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn withOutput(output: &'a str) -> Self {
        Self {
            output: Some(output),
        }
    }
    pub fn getOutputFile(&self) -> Option<&'a str> {
        self.output
    }
}

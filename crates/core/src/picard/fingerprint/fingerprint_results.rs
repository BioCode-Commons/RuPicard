//! Port of `picard/fingerprint/FingerprintResults.java` (owner: U-FP).

/*
 * The MIT License
 *
 * Copyright (c) 2010 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */

use super::match_results::MatchResults;
use crate::picard::nio::picard_hts_path::ResolvedPath;
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JResult};
use rupicard_jdk::java::util::tree_set::TreeSet;
use std::rc::Rc;

/// The match set is shared with every caller of getMatchResults.
pub struct FingerprintResults {
    input_file: Option<Rc<ResolvedPath>>,
    read_group: Option<Rc<JStr>>,
    sample_alias: Option<Rc<JStr>>,
    match_results: TreeSet<MatchResults>,
}
#[allow(non_snake_case)]
impl FingerprintResults {
    pub fn new(
        input_file: Option<Rc<ResolvedPath>>,
        read_group: Option<Rc<JStr>>,
        sample_alias: Option<Rc<JStr>>,
    ) -> Self {
        Self {
            input_file,
            read_group,
            sample_alias,
            match_results: TreeSet::new(),
        }
    }
    pub fn addResults(&self, result: Option<Rc<MatchResults>>) -> JResult<()> {
        self.match_results.add(result)?;
        Ok(())
    }
    pub fn getInputFile(&self) -> Option<Rc<ResolvedPath>> {
        self.input_file.clone()
    }
    pub fn getReadGroup(&self) -> Option<Rc<JStr>> {
        self.read_group.clone()
    }
    pub fn getSampleAlias(&self) -> Option<Rc<JStr>> {
        self.sample_alias.clone()
    }
    pub fn getMatchResults(&self) -> TreeSet<MatchResults> {
        self.match_results.clone()
    }
}
#[cfg(test)]
mod native_fingerprint_tests {
    use super::*;
    fn item(name: &str, lod: f64) -> Rc<MatchResults> {
        Rc::new(MatchResults::new(None, Some(Rc::new(name.into())), lod, 0., 0., 0., None).unwrap())
    }
    #[test]
    fn live_set_keeps_first_equal_item_and_orders_higher_scores_first() {
        let f = FingerprintResults::new(None, None, None);
        let s = f.getMatchResults();
        let a = item("A", 4.);
        f.addResults(Some(a.clone())).unwrap();
        f.addResults(Some(item("A", 4.))).unwrap();
        s.add(Some(item("B", 3.))).unwrap();
        assert_eq!(s.size(), 2);
        assert!(Rc::ptr_eq(&a, &s.first().unwrap()));
        assert!(s.remove(Some(&a)).unwrap());
        assert_eq!(f.getMatchResults().size(), 1);
    }
    #[test]
    fn nan_can_be_inserted_twice_and_never_found() {
        let f = FingerprintResults::new(None, None, None);
        let s = f.getMatchResults();
        let n = item("a", f64::NAN);
        f.addResults(Some(n.clone())).unwrap();
        f.addResults(Some(n.clone())).unwrap();
        assert_eq!(s.size(), 2);
        assert!(!s.contains(Some(&n)).unwrap());
        assert!(!s.remove(Some(&n)).unwrap());
    }
}

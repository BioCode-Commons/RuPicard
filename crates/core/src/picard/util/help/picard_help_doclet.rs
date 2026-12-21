//! Port of `picard/util/help/PicardHelpDoclet.java` (owner: X-NONE).
#![allow(non_snake_case)]

use super::{
    help_constants::HelpConstants, picard_help_doc_work_unit_handler::PicardHelpDocWorkUnitHandler,
};
use rupicard_barclay::help::null_pointer;
pub use rupicard_barclay::help::{
    Bindings, Class, ClassKind, CommandLineProperties, DocumentedFeature, Element, HelpDoclet,
    Property, Rows, StringMap,
};
use rupicard_jdk::java::lang::throwable::JResult;

pub type DocWorkUnit<'a> =
    rupicard_barclay::help::DocWorkUnit<'a, PicardHelpDocWorkUnitHandler<'a>>;

/// A caller with parsed class and element metadata supplies the source
/// environment. A newly constructed, detached doclet lacks that context.
#[derive(Default)]
pub struct PicardHelpDoclet {
    pub source_available: bool,
}
impl HelpDoclet for PicardHelpDoclet {
    fn has_environment(&self) -> bool {
        self.source_available
    }
}
impl PicardHelpDoclet {
    pub fn getIndexTemplateName(&self) -> &'static str {
        "generic.index.template.html"
    }

    pub fn createWorkUnit<'a>(
        &'a self,
        classElement: Option<&'a Element>,
        clazz: Option<&'a Class>,
        documentedFeature: Option<&'a DocumentedFeature>,
    ) -> JResult<DocWorkUnit<'a>> {
        DocWorkUnit::create(
            PicardHelpDocWorkUnitHandler::new(Some(self)),
            self.has_environment(),
            classElement,
            clazz,
            documentedFeature,
        )
    }
    pub fn getGroupMap(&self, docWorkUnit: Option<&DocWorkUnit<'_>>) -> JResult<StringMap> {
        let work=docWorkUnit.ok_or_else(||null_pointer(r#"Cannot invoke "org.broadinstitute.barclay.help.DocWorkUnit.getGroupName()" because "workUnit" is null"#))?;
        let mut root = work.group_map();
        root.put(
            "supercat",
            HelpConstants::getSuperCategoryProperty(&work.group_name).into(),
        );
        Ok(root)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn annotation_validation_precedes_element_and_class() {
        let d = PicardHelpDoclet::default();
        let e = d.createWorkUnit(None, None, None).err().unwrap();
        assert_eq!(
            e.message.unwrap().to_string(),
            "DocumentedFeature annotation cannot be null"
        );
        assert_eq!(d.getIndexTemplateName(), "generic.index.template.html");
    }
    #[test]
    fn group_map_is_fresh_and_java_word_characters_are_ascii() {
        let d = PicardHelpDoclet {
            source_available: true,
        };
        let f = DocumentedFeature {
            group_name: "Metrics - a_β 12".into(),
            ..Default::default()
        };
        let e = Element::default();
        let c = Class::default();
        let u = d.createWorkUnit(Some(&e), Some(&c), Some(&f)).unwrap();
        let mut first = d.getGroupMap(Some(&u)).unwrap();
        first.put("name", "changed".into());
        let second = d.getGroupMap(Some(&u)).unwrap();
        assert_eq!(second.get("name"), Some(&f.group_name));
        assert_eq!(second.get("id").unwrap(), "Metricsa_12");
        assert_eq!(second.get("supercat").unwrap(), "other");
    }
}

//! Port of `picard/util/help/PicardHelpDocWorkUnitHandler.java` (owner: X-NONE).
#![allow(non_snake_case)]

use super::picard_help_doclet::DocWorkUnit;
use rupicard_barclay::help::{
    ClassKind, HelpDoclet, Property, Rows, StringMap, custom_bindings, null_pointer,
};
use rupicard_jdk::java::lang::throwable::JResult;

#[derive(Clone, Copy)]
pub struct PicardHelpDocWorkUnitHandler<'a> {
    pub doclet: Option<&'a dyn HelpDoclet>,
}
impl<'a> PicardHelpDocWorkUnitHandler<'a> {
    pub fn new(doclet: Option<&'a dyn HelpDoclet>) -> Self {
        // Barclay validates its message literal here. A null doclet is
        // accepted and fails later if a binding needs its environment.
        Self { doclet }
    }
    pub fn getTagFilterPrefix(&self) -> &'static str {
        "picard"
    }
    pub fn getTemplateName(&self, workUnit: Option<&DocWorkUnit<'_>>) -> JResult<&'static str> {
        let work=workUnit.ok_or_else(||null_pointer(r#"Cannot invoke "org.broadinstitute.barclay.help.DocWorkUnit.getClazz()" because "workUnit" is null"#))?;
        Ok(if work.class.kind == ClassKind::Metric {
            "metrics.template.html"
        } else {
            "generic.template.html"
        })
    }
    pub fn addCustomBindings(&self, currentWorkUnit: Option<&mut DocWorkUnit<'_>>) -> JResult<()> {
        let work = custom_bindings(self.doclet, currentWorkUnit, self.getTagFilterPrefix())?;
        match work.class.kind {
            ClassKind::Command => {
                let p=work.class.program.as_ref().ok_or_else(||null_pointer(r#"Cannot invoke "org.broadinstitute.barclay.argparser.CommandLineProgramProperties.summary()" because "clpProperties" is null"#))?;
                work.root.put("summary", Property::Text(p.summary.clone()));
            }
            ClassKind::Metric => {
                work.root
                    .put("summary", Property::Text(work.summary.clone()));
                let metrics = Rows::default();
                work.root.put("metrics", Property::Rows(metrics.clone()));
                for name in &work.class.public_fields {
                    if let Some(doc) = work.element.field_comment(name) {
                        let mut entry = StringMap::default();
                        entry.put("name", name.clone());
                        entry.put("summary", doc.into());
                        metrics.borrow_mut().push(entry);
                    }
                }
            }
            ClassKind::Other => {}
        }
        Ok(())
    }
}
#[cfg(test)]
mod tests {
    use super::super::picard_help_doclet::{Class, DocumentedFeature, Element, PicardHelpDoclet};
    use super::*;
    #[test]
    fn tag_state_survives_missing_program_annotation() {
        let d = PicardHelpDoclet {
            source_available: true,
        };
        let c = Class {
            kind: ClassKind::Command,
            ..Default::default()
        };
        let e = Element {
            inline_tags: vec![("picard.key".into(), vec!["v".into()])],
            ..Default::default()
        };
        let f = DocumentedFeature::default();
        let mut u = d.createWorkUnit(Some(&e), Some(&c), Some(&f)).unwrap();
        let handler = u.handler;
        assert!(handler.addCustomBindings(Some(&mut u)).is_err());
        assert!(matches!(u.root.get("key"),Some(Property::Text(s)) if s=="v"));
    }
    #[test]
    fn bound_metric_rows_are_fresh_in_reflection_order() {
        let d = PicardHelpDoclet {
            source_available: true,
        };
        let c = Class {
            kind: ClassKind::Metric,
            public_fields: vec!["Y".into(), "A".into(), "B".into(), "Y".into()],
            ..Default::default()
        };
        let e = Element {
            declared_fields: vec![("A".into(), "".into()), ("Y".into(), "text".into())],
            ..Default::default()
        };
        let f = DocumentedFeature::default();
        let mut u = d.createWorkUnit(Some(&e), Some(&c), Some(&f)).unwrap();
        let handler = u.handler;
        handler.addCustomBindings(Some(&mut u)).unwrap();
        let Some(Property::Rows(first)) = u.root.get("metrics") else {
            panic!()
        };
        let first = first.clone();
        assert_eq!(
            first
                .borrow()
                .iter()
                .map(|r| r.get("name").unwrap().clone())
                .collect::<Vec<_>>(),
            ["Y", "A", "Y"]
        );
        handler.addCustomBindings(Some(&mut u)).unwrap();
        let Some(Property::Rows(next)) = u.root.get("metrics") else {
            panic!()
        };
        assert!(!std::rc::Rc::ptr_eq(&first, next));
    }
}

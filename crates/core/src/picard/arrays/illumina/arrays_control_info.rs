//! Port of picard.arrays.illumina.ArraysControlInfo.
#![allow(non_snake_case)]

use std::borrow::Cow;

#[derive(Clone, Debug)]
pub struct ArraysControlInfo {
    control: Cow<'static, str>,
    category: Cow<'static, str>,
    red: i32,
    green: i32,
}

// Keep the GTC writer's control names and the VCF reader's ordered objects together.
macro_rules! controls {
    ($(($control:literal, $category:literal)),+ $(,)?) => {
        pub(in crate::picard::arrays) const CONTROLS: &[(&str, &str)] = &[$(($control, $category)),+];
        impl ArraysControlInfo {
            pub const CONTROL_INFO: [Self; CONTROLS.len()] = [$(Self {
                control: Cow::Borrowed($control),
                category: Cow::Borrowed($category),
                red: 0,
                green: 0,
            }),+];
        }
    };
}

controls! {
    ("DNP(High)", "Staining"),
    ("DNP(Bgnd)", "Staining"),
    ("Biotin(High)", "Staining"),
    ("Biotin(Bgnd)", "Staining"),
    ("Extension(A)", "Extension"),
    ("Extension(T)", "Extension"),
    ("Extension(C)", "Extension"),
    ("Extension(G)", "Extension"),
    ("TargetRemoval", "TargetRemoval"),
    ("Hyb(High)", "Hybridization"),
    ("Hyb(Medium)", "Hybridization"),
    ("Hyb(Low)", "Hybridization"),
    ("String(PM)", "Stringency"),
    ("String(MM)", "Stringency"),
    ("NSB(Bgnd)Red", "Non-SpecificBinding"),
    ("NSB(Bgnd)Purple", "Non-SpecificBinding"),
    ("NSB(Bgnd)Blue", "Non-SpecificBinding"),
    ("NSB(Bgnd)Green", "Non-SpecificBinding"),
    ("NP(A)", "Non-Polymorphic"),
    ("NP(T)", "Non-Polymorphic"),
    ("NP(C)", "Non-Polymorphic"),
    ("NP(G)", "Non-Polymorphic"),
    ("Restore", "Restoration"),
}

impl ArraysControlInfo {
    pub fn new(
        control: impl Into<String>,
        category: impl Into<String>,
        red: i32,
        green: i32,
    ) -> Self {
        Self {
            control: Cow::Owned(control.into()),
            category: Cow::Owned(category.into()),
            red,
            green,
        }
    }

    pub fn getCategory(&self) -> &str {
        &self.category
    }

    pub fn getControl(&self) -> &str {
        &self.control
    }

    pub fn toString(&self) -> String {
        format!("{}|{}", self.control, self.category)
    }

    pub fn getGreen(&self) -> i32 {
        self.green
    }

    pub fn getRed(&self) -> i32 {
        self.red
    }

    pub fn fullString(&self) -> String {
        format!("{}|{}|{}", self.toString(), self.red, self.green)
    }
}

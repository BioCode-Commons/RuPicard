//! Port of picard.arrays.illumina.InfiniumTransformation.
#![allow(non_snake_case)]

/// Java initializes all thirteen fields to positive zero.
#[derive(Clone, Copy, Debug, Default)]
pub struct InfiniumTransformation {
    version: i32,
    offsetX: f32,
    offsetY: f32,
    scaleX: f32,
    scaleY: f32,
    shear: f32,
    theta: f32,
    reserved1: f32,
    reserved2: f32,
    reserved3: f32,
    reserved4: f32,
    reserved5: f32,
    reserved6: f32,
}

impl InfiniumTransformation {
    pub fn getVersion(&self) -> i32 {
        self.version
    }

    pub fn setVersion(&mut self, version: i32) {
        self.version = version;
    }

    pub fn getOffsetX(&self) -> f32 {
        self.offsetX
    }

    pub fn setOffsetX(&mut self, offsetX: f32) {
        self.offsetX = offsetX;
    }

    pub fn getOffsetY(&self) -> f32 {
        self.offsetY
    }

    pub fn setOffsetY(&mut self, offsetY: f32) {
        self.offsetY = offsetY;
    }

    pub fn getScaleX(&self) -> f32 {
        self.scaleX
    }

    pub fn setScaleX(&mut self, scaleX: f32) {
        self.scaleX = scaleX;
    }

    pub fn getScaleY(&self) -> f32 {
        self.scaleY
    }

    pub fn setScaleY(&mut self, scaleY: f32) {
        self.scaleY = scaleY;
    }

    pub fn getShear(&self) -> f32 {
        self.shear
    }

    pub fn setShear(&mut self, shear: f32) {
        self.shear = shear;
    }

    pub fn getTheta(&self) -> f32 {
        self.theta
    }

    pub fn setTheta(&mut self, theta: f32) {
        self.theta = theta;
    }

    pub fn getReserved1(&self) -> f32 {
        self.reserved1
    }

    pub fn setReserved1(&mut self, reserved1: f32) {
        self.reserved1 = reserved1;
    }

    pub fn getReserved2(&self) -> f32 {
        self.reserved2
    }

    pub fn setReserved2(&mut self, reserved2: f32) {
        self.reserved2 = reserved2;
    }

    pub fn getReserved3(&self) -> f32 {
        self.reserved3
    }

    pub fn setReserved3(&mut self, reserved3: f32) {
        self.reserved3 = reserved3;
    }

    pub fn getReserved4(&self) -> f32 {
        self.reserved4
    }

    pub fn setReserved4(&mut self, reserved4: f32) {
        self.reserved4 = reserved4;
    }

    pub fn getReserved5(&self) -> f32 {
        self.reserved5
    }

    pub fn setReserved5(&mut self, reserved5: f32) {
        self.reserved5 = reserved5;
    }

    pub fn getReserved6(&self) -> f32 {
        self.reserved6
    }

    pub fn setReserved6(&mut self, reserved6: f32) {
        self.reserved6 = reserved6;
    }
}

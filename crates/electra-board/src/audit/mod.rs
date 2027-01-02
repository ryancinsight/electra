//! Adversarial DFM and physical-integrity board critic.
//!
//! Surfaces layout, routing, signal-integrity, power-integrity, and manufacturing risks via
//! [`audit`], [`audit_with_policy`], and [`audit_with_field`], and rasterises hotspot feedback
//! into a placement [`CongestionField`](crate::place::CongestionField) via [`weakness_field`].

pub mod antenna;
pub mod critic;
pub mod crosstalk;
pub mod detect_diff_pair;
pub mod detect_high_speed;
pub mod detect_power;
pub mod detect_track;
pub mod fault_report;
pub mod guard_ring;
pub mod net_util;
pub mod policy;
mod reference;
pub mod shorts;

pub use antenna::{copper_area_per_layer, copper_imbalance};
pub use critic::{
    audit, audit_with_field, audit_with_policy, rasterize_hotspots, rasterize_hotspots_radius,
    weakness_field,
};
pub use crosstalk::emi_hotspots;
pub use fault_report::FaultReport;
pub use policy::{AuditPolicy, FieldAudit, NoFieldAudit};

//! [`RoutingCost`] trait bridge for [`PhysicsCost`].

use crate::board::{LayerId, NetClassKind};
use crate::geom::Point;

use super::physics::{
    HIGH_SPEED_EDGE_PENALTY, HIGH_SPEED_SPACING_PENALTY, HIGH_SPEED_VIA_MULTIPLIER,
    INNER_DUAL_GROUND_PENALTY, POWER_REFERENCE_PENALTY, PhysicsCost, REFERENCE_MARGIN_PENALTY,
    REFERENCE_PLANE_PENALTY,
};
use super::routing_cost::RoutingCost;

impl RoutingCost for PhysicsCost {
    fn node_base(&self, p: Point, layer: LayerId, class: NetClassKind) -> f64 {
        let layer_idx = layer.0 as usize;
        if self.spec.nx == 0
            || self.spec.ny == 0
            || self.spec.nlayers == 0
            || self.spec.pitch.0 <= 0
            || layer_idx >= self.spec.nlayers
        {
            return f64::INFINITY;
        }
        let (ix, iy) = self.spec.cell_of(p);
        let c = iy * self.spec.nx + ix;
        let lc = layer_idx * self.spec.nx * self.spec.ny + c;
        if c >= self.lv_field.len() || lc >= self.reference_field.len() {
            return f64::INFINITY;
        }
        let hazard = match class {
            NetClassKind::Hv => self.lv_field[c] as f64,
            _ => self.hv_field[c] as f64,
        };
        let reference_penalty = match class {
            NetClassKind::Hv | NetClassKind::Signal => {
                self.reference_field[lc] as f64 * REFERENCE_PLANE_PENALTY
            }
            NetClassKind::Power | NetClassKind::Ground => 0.0,
        };
        let reference_margin_penalty = match class {
            NetClassKind::Hv | NetClassKind::Signal => {
                let budget = match class {
                    NetClassKind::Hv => self.hv_reference_margin_budget,
                    NetClassKind::Signal => self.signal_reference_margin_budget,
                    NetClassKind::Power | NetClassKind::Ground => 0.0,
                };
                let margin = self.reference_margin_nm[lc] as f64;
                if budget > 0.0 && margin.is_finite() {
                    ((budget - margin) / budget).clamp(0.0, 1.0) * REFERENCE_MARGIN_PENALTY
                } else {
                    0.0
                }
            }
            NetClassKind::Power | NetClassKind::Ground => 0.0,
        };
        let high_speed_edge_penalty = match class {
            NetClassKind::Hv | NetClassKind::Signal => {
                self.high_speed_edge_field[c] as f64 * HIGH_SPEED_EDGE_PENALTY
            }
            NetClassKind::Power | NetClassKind::Ground => 0.0,
        };
        let inner_ground_penalty = match class {
            NetClassKind::Hv | NetClassKind::Signal => {
                self.inner_dual_ground_field[lc] as f64 * INNER_DUAL_GROUND_PENALTY
            }
            NetClassKind::Power | NetClassKind::Ground => 0.0,
        };
        let high_speed_spacing_penalty = match class {
            NetClassKind::Hv | NetClassKind::Signal => {
                self.high_speed_spacing_field[lc] as f64 * HIGH_SPEED_SPACING_PENALTY
                    + self.high_speed_adjacent_layer_spacing_field[lc] as f64
                        * HIGH_SPEED_SPACING_PENALTY
            }
            NetClassKind::Power | NetClassKind::Ground => 0.0,
        };
        let power_reference_penalty = match class {
            NetClassKind::Hv | NetClassKind::Signal => {
                self.power_reference_field[lc] as f64 * POWER_REFERENCE_PENALTY
            }
            NetClassKind::Power | NetClassKind::Ground => 0.0,
        };
        1.0 + self.creepage_weight * hazard
            + self.layer_affinity(layer, class)
            + self.top_side_affinity(layer, class)
            + reference_penalty
            + reference_margin_penalty
            + inner_ground_penalty
            + high_speed_spacing_penalty
            + power_reference_penalty
            + high_speed_edge_penalty
    }

    fn via_cost(&self, class: NetClassKind) -> f64 {
        match class {
            NetClassKind::Hv | NetClassKind::Signal => self.via_cost * HIGH_SPEED_VIA_MULTIPLIER,
            NetClassKind::Power | NetClassKind::Ground => self.via_cost,
        }
    }
}

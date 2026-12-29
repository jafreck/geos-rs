//! Utility for assembling simple and compound curves from linear and circular arc
//! coordinate sequences (`geos::geom::util::CurveBuilder`), matching GEOS 3.15.1
//! (`include/geos/geom/util/CurveBuilder.h` and `src/geom/util/CurveBuilder.cpp`).

use crate::core::{CoordinateSequence, GeosError, GeosResult};

use crate::geom::curve::{Curve, CurveRef, SimpleCurve, SimpleCurveRef};
use crate::geom::factory::GeometryFactory;

/// Assists in constructing a simple or compound [`Curve`] (`LineString`, `LinearRing`,
/// `CircularString`, or `CompoundCurve`) by incrementally appending linear and circular
/// coordinate sequences, such as when assembling edges or converting linestrings to curves.
///
/// Mirrors `geos::geom::util::CurveBuilder` in GEOS 3.15.1.
#[derive(Debug)]
pub struct CurveBuilder {
    pts: Vec<(CoordinateSequence, bool)>,
    gfact: GeometryFactory,
    has_z: bool,
    has_m: bool,
    output_linear_ring: bool,
}

impl CurveBuilder {
    /// Creates a new `CurveBuilder` backed by `gfact` with explicit `(has_z, has_m)` flags.
    ///
    /// By default, `output_linear_ring` is `true` (a single closed linear sequence with at least
    /// 4 vertices produces a [`crate::geom::LinearRing`]).
    #[inline]
    pub const fn new(gfact: GeometryFactory, has_z: bool, has_m: bool) -> Self {
        Self {
            pts: Vec::new(),
            gfact,
            has_z,
            has_m,
            output_linear_ring: true,
        }
    }

    /// Returns a reference to the [`GeometryFactory`] used by this builder.
    #[inline]
    pub const fn factory(&self) -> &GeometryFactory {
        &self.gfact
    }

    /// Returns `true` if Z ordinates are tracked by this builder.
    #[inline]
    pub const fn has_z(&self) -> bool {
        self.has_z
    }

    /// Returns `true` if M ordinates are tracked by this builder.
    #[inline]
    pub const fn has_m(&self) -> bool {
        self.has_m
    }

    /// Returns `true` if at least one coordinate sequence has been started.
    #[inline]
    pub fn has_active_sequence(&self) -> bool {
        !self.pts.is_empty()
    }

    /// Returns `true` if there is an active sequence and it is curved (`CircularString`).
    #[inline]
    pub fn is_curved(&self) -> bool {
        self.pts.last().is_some_and(|&(_, curved)| curved)
    }

    /// Returns whether a single closed linear sequence will be emitted as a [`crate::geom::LinearRing`].
    #[inline]
    pub const fn output_linear_ring(&self) -> bool {
        self.output_linear_ring
    }

    /// Configures whether a single closed linear sequence should be emitted as a
    /// [`crate::geom::LinearRing`] (`true`, default) or a [`crate::geom::LineString`] (`false`).
    #[inline]
    pub fn set_output_linear_ring(&mut self, output_linear_ring: bool) {
        self.output_linear_ring = output_linear_ring;
    }

    /// Appends all coordinates from a [`CurveRef`] (`LineString`, `LinearRing`,
    /// `CircularString`, or `CompoundCurve`).
    pub fn add_curve(&mut self, geom: CurveRef<'_>) {
        match geom {
            CurveRef::CompoundCurve(cc) => {
                for curve in cc.curves() {
                    self.add_simple_curve(curve.as_ref());
                }
            }
            CurveRef::LineString(ls) => self.add_sequence(ls.coordinates_ro(), false),
            CurveRef::LinearRing(lr) => self.add_sequence(lr.coordinates_ro(), false),
            CurveRef::CircularString(cs) => self.add_sequence(cs.coordinates_ro(), true),
        }
    }

    /// Appends all coordinates from a [`SimpleCurveRef`].
    pub fn add_simple_curve(&mut self, geom: SimpleCurveRef<'_>) {
        match geom {
            SimpleCurveRef::LineString(ls) => self.add_sequence(ls.coordinates_ro(), false),
            SimpleCurveRef::LinearRing(lr) => self.add_sequence(lr.coordinates_ro(), false),
            SimpleCurveRef::CircularString(cs) => self.add_sequence(cs.coordinates_ro(), true),
        }
    }

    /// Appends all coordinates from `coords` in forward order.
    #[inline]
    pub fn add_sequence(&mut self, coords: &CoordinateSequence, is_curved: bool) {
        self.add_sequence_directed(coords, is_curved, true);
    }

    /// Appends all coordinates from `coords` in forward (`is_forward == true`) or
    /// reverse (`is_forward == false`) order.
    pub fn add_sequence_directed(
        &mut self,
        coords: &CoordinateSequence,
        is_curved: bool,
        is_forward: bool,
    ) {
        if coords.is_empty() {
            return;
        }
        if is_forward {
            self.add_range(coords, 0, coords.len() - 1, is_curved);
        } else {
            self.add_range(coords, coords.len() - 1, 0, is_curved);
        }
    }

    /// Appends coordinates from `src` between indices `from` and `to` (inclusive).
    ///
    /// If `from > to`, coordinates are appended in reverse order from `from` down to `to`.
    /// Consecutive 2D-duplicate vertices within a sequence are suppressed, and when the first
    /// appended vertex matches the current final vertex in 2D, any missing (`NaN`) Z/M ordinate
    /// on either side of the junction is populated from the other side.
    pub fn add_range(&mut self, src: &CoordinateSequence, from: usize, to: usize, is_curved: bool) {
        if src.is_empty() {
            return;
        }
        assert!(
            from < src.len() && to < src.len(),
            "CurveBuilder::add_range indices ({from}, {to}) out of bounds for length {}",
            src.len()
        );

        let insertion_pos = {
            let dst = self.get_seq(is_curved);
            let pos = dst.len();
            if from > to {
                for idx in (to..=from).rev() {
                    dst.push_unique(src.get_xyzm(idx), false);
                }
            } else {
                dst.append_range_unique(src, from, to, false);
            }
            pos
        };

        // Reconcile Z/M values at the junction when the initial point of the added
        // sequence equals the current final point in 2D.
        if !self.has_z && !self.has_m {
            return;
        }

        if insertion_pos == 0 {
            let len = self.pts.len();
            if len < 2 {
                return;
            }
            let (head, tail) = self.pts.split_at_mut(len - 1);
            let prev = &mut head[len - 2].0;
            let dst = &mut tail[0].0;
            if prev.is_empty() || dst.is_empty() {
                return;
            }
            let prev_pos = prev.len() - 1;
            if !prev.get_xy(prev_pos).equals_2d(&src.get_xy(from)) {
                return;
            }
            if self.has_z {
                let curr_z = src.get_z(from);
                let prev_z = prev.get_z(prev_pos);
                if prev_z.is_nan() && !curr_z.is_nan() {
                    prev.set_z(prev_pos, curr_z);
                }
                if curr_z.is_nan() && !prev_z.is_nan() {
                    dst.set_z(0, prev_z);
                }
            }
            if self.has_m {
                let curr_m = src.get_m(from);
                let prev_m = prev.get_m(prev_pos);
                if prev_m.is_nan() && !curr_m.is_nan() {
                    prev.set_m(prev_pos, curr_m);
                }
                if curr_m.is_nan() && !prev_m.is_nan() {
                    dst.set_m(0, prev_m);
                }
            }
        } else {
            let dst = &mut self.pts.last_mut().expect("active sequence").0;
            let prev_pos = insertion_pos - 1;
            if !dst.get_xy(prev_pos).equals_2d(&src.get_xy(from)) {
                return;
            }
            if self.has_z {
                let curr_z = src.get_z(from);
                let prev_z = dst.get_z(prev_pos);
                if prev_z.is_nan() && !curr_z.is_nan() {
                    dst.set_z(prev_pos, curr_z);
                }
            }
            if self.has_m {
                let curr_m = src.get_m(from);
                let prev_m = dst.get_m(prev_pos);
                if prev_m.is_nan() && !curr_m.is_nan() {
                    dst.set_m(prev_pos, curr_m);
                }
            }
        }
    }

    /// Synchronizes Z and M ordinates between the first and last vertices of a closed curve
    /// when one side is `NaN` and the other is finite.
    ///
    /// Returns [`GeosError::Generic`] if the built curve is not closed in 2D.
    pub fn match_ring_zm(&mut self) -> GeosResult<()> {
        if self.pts.is_empty() {
            return Ok(());
        }

        let last_idx = self.pts.len() - 1;
        let first_empty = self.pts[0].0.is_empty();
        let last_len = self.pts[last_idx].0.len();
        if first_empty || last_len == 0 {
            return Err(GeosError::generic(
                "CurveBuilder::matchRingZM called on non-ring",
            ));
        }

        let first_xy = self.pts[0].0.get_xy(0);
        let last_xy = self.pts[last_idx].0.get_xy(last_len - 1);
        if !first_xy.equals_2d(&last_xy) {
            return Err(GeosError::generic(
                "CurveBuilder::matchRingZM called on non-ring",
            ));
        }

        if self.has_z {
            let first_z = self.pts[0].0.get_z(0);
            let last_z = self.pts[last_idx].0.get_z(last_len - 1);
            if first_z.is_nan() && !last_z.is_nan() {
                self.pts[0].0.set_z(0, last_z);
            }
            if last_z.is_nan() && !first_z.is_nan() {
                self.pts[last_idx].0.set_z(last_len - 1, first_z);
            }
        }

        if self.has_m {
            let first_m = self.pts[0].0.get_m(0);
            let last_m = self.pts[last_idx].0.get_m(last_len - 1);
            if first_m.is_nan() && !last_m.is_nan() {
                self.pts[0].0.set_m(0, last_m);
            }
            if last_m.is_nan() && !first_m.is_nan() {
                self.pts[last_idx].0.set_m(last_len - 1, first_m);
            }
        }

        Ok(())
    }

    /// Closes the curve into a ring, if not already closed, by appending a linear segment
    /// connecting the final vertex back to the initial vertex.
    ///
    /// If already closed in 2D, reconciles start/end Z and M values via [`Self::match_ring_zm`].
    pub fn close_ring(&mut self) {
        if self.pts.is_empty() {
            return;
        }
        let last_idx = self.pts.len() - 1;
        if self.pts[0].0.is_empty() || self.pts[last_idx].0.is_empty() {
            return;
        }

        let first = self.pts[0].0.get_xyzm(0);
        let last_len = self.pts[last_idx].0.len();
        let last = self.pts[last_idx].0.get_xyzm(last_len - 1);

        if first.equals_2d(&last) {
            let _ = self.match_ring_zm();
            return;
        }

        if self.is_curved() {
            self.get_seq(false).push(last);
        }
        self.get_seq(false).push(first);
    }

    /// Consumes the accumulated sequences and returns the resulting [`Curve`]:
    /// - empty -> empty `LineString` with `(has_z, has_m)`
    /// - single curved sequence -> `CircularString`
    /// - single linear ring sequence with `output_linear_ring == true` -> `LinearRing`
    /// - single linear sequence -> `LineString`
    /// - multiple alternating sequences -> `CompoundCurve`
    pub fn get_geometry(&mut self) -> GeosResult<Curve> {
        let mut pts = std::mem::take(&mut self.pts);
        if pts.is_empty() {
            return Ok(Curve::LineString(
                self.gfact.create_empty_line_string(self.has_z, self.has_m),
            ));
        }

        if pts.len() == 1 {
            let (seq, is_curve) = pts.pop().expect("len == 1");
            if is_curve {
                return Ok(Curve::CircularString(
                    self.gfact.create_circular_string(seq)?,
                ));
            }
            if self.output_linear_ring && seq.is_ring() {
                return Ok(Curve::LinearRing(self.gfact.create_linear_ring(seq)?));
            }
            return Ok(Curve::LineString(self.gfact.create_line_string(seq)?));
        }

        let mut curves = Vec::with_capacity(pts.len());
        for (seq, is_curve) in pts {
            if is_curve {
                curves.push(SimpleCurve::CircularString(
                    self.gfact.create_circular_string(seq)?,
                ));
            } else {
                curves.push(SimpleCurve::LineString(self.gfact.create_line_string(seq)?));
            }
        }

        Ok(Curve::CompoundCurve(
            self.gfact.create_compound_curve(curves)?,
        ))
    }

    /// Consuming convenience wrapper around [`Self::get_geometry`].
    #[inline]
    pub fn into_geometry(mut self) -> GeosResult<Curve> {
        self.get_geometry()
    }

    /// Returns a mutable reference to the active [`CoordinateSequence`] matching `is_curved`,
    /// creating a new sequence if none exists or if the current active sequence has the
    /// opposite curvature flag.
    pub fn get_seq(&mut self, is_curved: bool) -> &mut CoordinateSequence {
        if self
            .pts
            .last()
            .map_or(true, |&(_, curved)| curved != is_curved)
        {
            self.pts.push((
                CoordinateSequence::with_zm(0, self.has_z, self.has_m),
                is_curved,
            ));
        }
        &mut self.pts.last_mut().expect("just ensured non-empty").0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coordinate, CoordinateXY, CoordinateXYZM};
    use crate::geom::geometry::GeometryTypeId;

    #[test]
    fn empty_builder_produces_empty_linestring_preserving_zm_and_srid() {
        let gf = GeometryFactory::with_srid(4326);
        let mut cb = CurveBuilder::new(gf, true, true);
        assert!(!cb.has_active_sequence());
        assert!(!cb.is_curved());
        assert!(cb.has_z());
        assert!(cb.has_m());

        let geom = cb.get_geometry().unwrap();
        assert_eq!(geom.geometry_type_id(), GeometryTypeId::LineString);
        assert!(geom.is_empty());
        assert!(geom.has_z());
        assert!(geom.has_m());
        assert_eq!(geom.srid(), 4326);
    }

    #[test]
    fn single_linear_ring_respects_output_linear_ring_flag() {
        let gf = GeometryFactory::new();
        let ring_seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(4.0, 0.0),
            CoordinateXY::new(4.0, 4.0),
            CoordinateXY::new(0.0, 4.0),
        ]);

        // Default: output_linear_ring = true -> closes into LinearRing
        let mut cb_ring = CurveBuilder::new(gf, false, false);
        cb_ring.add_sequence(&ring_seq, false);
        cb_ring.close_ring();
        let g_ring = cb_ring.get_geometry().unwrap();
        assert_eq!(g_ring.geometry_type_id(), GeometryTypeId::LinearRing);
        assert!(g_ring.is_closed());
        assert_eq!(g_ring.num_points(), 5);

        // output_linear_ring = false -> emits closed LineString
        let mut cb_ls = CurveBuilder::new(gf, false, false);
        cb_ls.set_output_linear_ring(false);
        cb_ls.add_sequence(&ring_seq, false);
        cb_ls.close_ring();
        let g_ls = cb_ls.get_geometry().unwrap();
        assert_eq!(g_ls.geometry_type_id(), GeometryTypeId::LineString);
        assert!(g_ls.is_closed());
        assert_eq!(g_ls.num_points(), 5);
    }

    #[test]
    fn joins_linear_and_circular_segments_and_closes_from_curved_section() {
        let gf = GeometryFactory::new();

        // Semicircle from (0,2) through (1,1) to (0,0), then close_ring adds linear (0,0)->(0,2)
        let arc_seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 2.0),
            CoordinateXY::new(1.0, 1.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        let mut cb = CurveBuilder::new(gf, false, false);
        cb.add_sequence(&arc_seq, true);
        assert!(cb.has_active_sequence());
        assert!(cb.is_curved());

        cb.close_ring();
        assert!(!cb.is_curved());

        let curve = cb.into_geometry().unwrap();
        assert_eq!(curve.geometry_type_id(), GeometryTypeId::CompoundCurve);
        assert!(curve.is_closed());
        let cc = curve.as_compound_curve().unwrap();
        assert_eq!(cc.num_curves(), 2);
        assert_eq!(
            cc.curve_n(0).unwrap().geometry_type_id(),
            GeometryTypeId::CircularString
        );
        assert_eq!(
            cc.curve_n(1).unwrap().geometry_type_id(),
            GeometryTypeId::LineString
        );
        assert_eq!(
            cc.curve_n(1).unwrap().coordinates_ro().to_vec_xy(),
            vec![CoordinateXY::new(0.0, 0.0), CoordinateXY::new(0.0, 2.0)]
        );
    }

    #[test]
    fn merges_consecutive_same_curvature_and_supports_reversed_ranges() {
        let gf = GeometryFactory::new();
        let s1 = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(2.0, 0.0),
        ]);
        // Second sequence given in reverse order: (5,0) -> (3,0) -> (2,0)
        let s2_rev = CoordinateSequence::from_xy(&[
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(3.0, 0.0),
            CoordinateXY::new(2.0, 0.0),
        ]);

        let mut cb = CurveBuilder::new(gf, false, false);
        cb.add_sequence(&s1, false);
        cb.add_sequence_directed(&s2_rev, false, false);

        let curve = cb.into_geometry().unwrap();
        assert_eq!(curve.geometry_type_id(), GeometryTypeId::LineString);
        assert_eq!(
            curve.as_line_string().unwrap().coordinates_ro().to_vec_xy(),
            vec![
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(3.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]
        );

        // Single CircularString merged from two adjacent arcs
        let a1 = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 1.0),
            CoordinateXY::new(2.0, 0.0),
        ]);
        let a2 = CoordinateSequence::from_xy(&[
            CoordinateXY::new(2.0, 0.0),
            CoordinateXY::new(3.0, -1.0),
            CoordinateXY::new(4.0, 0.0),
        ]);
        let mut cb_arc = CurveBuilder::new(gf, false, false);
        cb_arc.add_sequence(&a1, true);
        cb_arc.add_sequence(&a2, true);
        let cs = cb_arc.into_geometry().unwrap();
        assert_eq!(cs.geometry_type_id(), GeometryTypeId::CircularString);
        assert_eq!(cs.num_points(), 5);
    }

    #[test]
    fn add_curve_flattens_compound_curve_and_coalesces_adjacent_sections() {
        let gf = GeometryFactory::new();
        let ls1 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
            ]))
            .unwrap();
        let arc = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(2.0, 1.0),
                CoordinateXY::new(3.0, 0.0),
            ]))
            .unwrap();
        let ls2 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(3.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
            ]))
            .unwrap();
        let cc = gf
            .create_compound_curve(vec![ls1.into(), arc.into(), ls2.into()])
            .unwrap();
        let ls3 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]))
            .unwrap();

        let mut cb = CurveBuilder::new(gf, false, false);
        cb.add_curve(CurveRef::CompoundCurve(&cc));
        cb.add_curve(CurveRef::LineString(&ls3));
        let out = cb.into_geometry().unwrap();
        let out_cc = out.as_compound_curve().unwrap();
        // ls2 and ls3 coalesced into a single LineString section
        assert_eq!(out_cc.num_curves(), 3);
        assert_eq!(
            out_cc.curve_n(2).unwrap().coordinates_ro().to_vec_xy(),
            vec![
                CoordinateXY::new(3.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]
        );
    }

    #[test]
    fn reconciles_zm_at_junctions_and_on_ring_closure() {
        let gf = GeometryFactory::new();

        // Linear section ends at (1,0) with z=NaN, m=10; circular section starts at (1,0) with z=5, m=NaN
        let linear = CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(0.0, 0.0, f64::NAN, 1.0),
            CoordinateXYZM::new(1.0, 0.0, f64::NAN, 10.0),
        ]);
        let curved = CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(1.0, 0.0, 5.0, f64::NAN),
            CoordinateXYZM::new(0.5, 0.5, 6.0, 20.0),
            CoordinateXYZM::new(0.0, 0.0, 7.0, f64::NAN),
        ]);

        let mut cb = CurveBuilder::new(gf, true, true);
        cb.add_sequence(&linear, false);
        cb.add_sequence(&curved, true);
        // Already closed in 2D: close_ring reconciles start (z=NaN, m=1) with end (z=7, m=NaN)
        cb.close_ring();

        let out = cb.into_geometry().unwrap();
        let cc = out.as_compound_curve().unwrap();
        let sec0 = cc.curve_n(0).unwrap().coordinates_ro();
        let sec1 = cc.curve_n(1).unwrap().coordinates_ro();

        // Junction (1,0) got z=5 copied back to sec0[1] and m=10 copied forward to sec1[0]
        assert_eq!(sec0.get_z(1), 5.0);
        assert_eq!(sec0.get_m(1), 10.0);
        assert_eq!(sec1.get_z(0), 5.0);
        assert_eq!(sec1.get_m(0), 10.0);

        // Ring closure (0,0) got z=7 copied to sec0[0] and m=1 copied to sec1[2]
        assert_eq!(sec0.get_z(0), 7.0);
        assert_eq!(sec0.get_m(0), 1.0);
        assert_eq!(sec1.get_z(2), 7.0);
        assert_eq!(sec1.get_m(2), 1.0);

        // Same-sequence junction fills NaN Z on duplicate skipped vertex
        let s_a = CoordinateSequence::from_xyz_explicit(&[
            Coordinate::new_xyz(0.0, 0.0, 1.0),
            Coordinate::new_xyz(2.0, 0.0, f64::NAN),
        ]);
        let s_b = CoordinateSequence::from_xyz_explicit(&[
            Coordinate::new_xyz(2.0, 0.0, 9.0),
            Coordinate::new_xyz(4.0, 0.0, 3.0),
        ]);
        let mut cb2 = CurveBuilder::new(gf, true, false);
        cb2.add_sequence(&s_a, false);
        cb2.add_sequence(&s_b, false);
        let merged = cb2.into_geometry().unwrap();
        let seq = merged.as_line_string().unwrap().coordinates_ro();
        assert_eq!(seq.len(), 3);
        assert_eq!(seq.get_z(1), 9.0);
    }

    #[test]
    fn match_ring_zm_rejects_non_ring() {
        let gf = GeometryFactory::new();
        let open = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 0.0),
        ]);
        let mut cb = CurveBuilder::new(gf, false, false);
        cb.add_sequence(&open, false);
        assert!(cb.match_ring_zm().is_err());
    }
}

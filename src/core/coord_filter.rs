//! Coordinate and sequence visitor/filter traits and standard collector filters
//! matching GEOS 3.15.1 (`CoordinateFilter.h`, `CoordinateSequenceFilter.h`,
//! `CoordinateArrayFilter.h`, `UniqueCoordinateArrayFilter.h`).

use std::collections::BTreeSet;

use crate::core::coord::{
    Coord, CoordKey2D, Coordinate, CoordinateXY, CoordinateXYM, CoordinateXYZM,
};
use crate::core::coord_seq::CoordinateSequence;

/// Read-only coordinate visitor mirroring `geos::geom::CoordinateFilter::filter_ro`.
///
/// Implementors must handle `filter_xy`; higher-dimensionality methods default to
/// forwarding to lower-dimensional views matching GEOS C++'s inheritance chain
/// (`XYZM -> XYZ -> XY`, `XYM -> XY`).
pub trait CoordinateFilter {
    /// Returns `true` if traversal can stop early.
    #[inline]
    fn is_done(&self) -> bool {
        false
    }

    /// Visits a 2D coordinate.
    fn filter_xy(&mut self, coord: &CoordinateXY);

    /// Visits a 3D XYZ coordinate (defaults to [`Self::filter_xy`]).
    #[inline]
    fn filter_xyz(&mut self, coord: &Coordinate) {
        self.filter_xy(&coord.to_xy());
    }

    /// Visits a 3D XYM coordinate (defaults to [`Self::filter_xy`]).
    #[inline]
    fn filter_xym(&mut self, coord: &CoordinateXYM) {
        self.filter_xy(&coord.to_xy());
    }

    /// Visits a 4D XYZM coordinate (defaults to [`Self::filter_xyz`]).
    #[inline]
    fn filter_xyzm(&mut self, coord: &CoordinateXYZM) {
        self.filter_xyz(&coord.to_xyz());
    }
}

/// Read-write coordinate mutator mirroring `geos::geom::CoordinateFilter::filter_rw`.
///
/// Implementors must handle `filter_xy_mut`; higher-dimensionality methods default to
/// mutating lower-dimensional projections while preserving higher ordinates, matching
/// GEOS C++'s `XYZM -> XYZ -> XY` and `XYM -> XY` dispatch chain.
pub trait CoordinateMutator {
    /// Returns `true` if traversal can stop early.
    #[inline]
    fn is_done(&self) -> bool {
        false
    }

    /// Mutates a 2D coordinate in place.
    fn filter_xy_mut(&mut self, coord: &mut CoordinateXY);

    /// Mutates a 3D XYZ coordinate in place (defaults to mutating `x, y` via [`Self::filter_xy_mut`]).
    #[inline]
    fn filter_xyz_mut(&mut self, coord: &mut Coordinate) {
        let mut xy = coord.to_xy();
        self.filter_xy_mut(&mut xy);
        coord.x = xy.x;
        coord.y = xy.y;
    }

    /// Mutates a 3D XYM coordinate in place (defaults to mutating `x, y` via [`Self::filter_xy_mut`]).
    #[inline]
    fn filter_xym_mut(&mut self, coord: &mut CoordinateXYM) {
        let mut xy = coord.to_xy();
        self.filter_xy_mut(&mut xy);
        coord.x = xy.x;
        coord.y = xy.y;
    }

    /// Mutates a 4D XYZM coordinate in place (defaults to mutating `x, y, z` via [`Self::filter_xyz_mut`]).
    #[inline]
    fn filter_xyzm_mut(&mut self, coord: &mut CoordinateXYZM) {
        let mut xyz = coord.to_xyz();
        self.filter_xyz_mut(&mut xyz);
        coord.x = xyz.x;
        coord.y = xyz.y;
        coord.z = xyz.z;
    }
}

/// Generic read-only inspector trait mirroring CRTP `geos::geom::CoordinateInspector<Derived>`.
///
/// Wrap an implementor in [`InspectorAdapter`] to pass it where a [`CoordinateFilter`] is expected.
pub trait GenericCoordinateInspector {
    /// Returns `true` if traversal can stop early.
    #[inline]
    fn is_done(&self) -> bool {
        false
    }

    /// Inspects a coordinate of any concrete [`Coord`] type.
    fn inspect<C: Coord>(&mut self, coord: &C);
}

/// Adapter exposing any [`GenericCoordinateInspector`] as a [`CoordinateFilter`].
#[derive(Debug, Clone)]
pub struct InspectorAdapter<T>(pub T);

impl<T: GenericCoordinateInspector> CoordinateFilter for InspectorAdapter<T> {
    #[inline]
    fn is_done(&self) -> bool {
        self.0.is_done()
    }

    #[inline]
    fn filter_xy(&mut self, coord: &CoordinateXY) {
        self.0.inspect(coord);
    }

    #[inline]
    fn filter_xyz(&mut self, coord: &Coordinate) {
        self.0.inspect(coord);
    }

    #[inline]
    fn filter_xym(&mut self, coord: &CoordinateXYM) {
        self.0.inspect(coord);
    }

    #[inline]
    fn filter_xyzm(&mut self, coord: &CoordinateXYZM) {
        self.0.inspect(coord);
    }
}

/// Generic read-write mutator trait mirroring CRTP `geos::geom::CoordinateMutator<Derived>`.
///
/// Wrap an implementor in [`MutatorAdapter`] to pass it where a [`CoordinateMutator`] is expected.
pub trait GenericCoordinateMutator {
    /// Returns `true` if traversal can stop early.
    #[inline]
    fn is_done(&self) -> bool {
        false
    }

    /// Mutates a coordinate of any concrete [`Coord`] type in place.
    fn mutate<C: Coord>(&mut self, coord: &mut C);
}

/// Adapter exposing any [`GenericCoordinateMutator`] as a [`CoordinateMutator`].
#[derive(Debug, Clone)]
pub struct MutatorAdapter<T>(pub T);

impl<T: GenericCoordinateMutator> CoordinateMutator for MutatorAdapter<T> {
    #[inline]
    fn is_done(&self) -> bool {
        self.0.is_done()
    }

    #[inline]
    fn filter_xy_mut(&mut self, coord: &mut CoordinateXY) {
        self.0.mutate(coord);
    }

    #[inline]
    fn filter_xyz_mut(&mut self, coord: &mut Coordinate) {
        self.0.mutate(coord);
    }

    #[inline]
    fn filter_xym_mut(&mut self, coord: &mut CoordinateXYM) {
        self.0.mutate(coord);
    }

    #[inline]
    fn filter_xyzm_mut(&mut self, coord: &mut CoordinateXYZM) {
        self.0.mutate(coord);
    }
}

/// Closure adapter turning an `FnMut(&CoordinateXY)` into a [`CoordinateFilter`].
pub struct FnCoordinateFilter<F>(pub F);

impl<F: FnMut(&CoordinateXY)> CoordinateFilter for FnCoordinateFilter<F> {
    #[inline]
    fn filter_xy(&mut self, coord: &CoordinateXY) {
        (self.0)(coord);
    }
}

/// Closure adapter turning an `FnMut(&mut CoordinateXY)` into a [`CoordinateMutator`].
pub struct FnCoordinateMutator<F>(pub F);

impl<F: FnMut(&mut CoordinateXY)> CoordinateMutator for FnCoordinateMutator<F> {
    #[inline]
    fn filter_xy_mut(&mut self, coord: &mut CoordinateXY) {
        (self.0)(coord);
    }
}

/// Visitor operating directly on indexed positions of a [`CoordinateSequence`],
/// mirroring `geos::geom::CoordinateSequenceFilter`.
pub trait CoordinateSequenceFilter {
    /// Read-only operation on coordinate `i` of `seq`.
    #[inline]
    fn filter_ro(&mut self, _seq: &CoordinateSequence, _i: usize) {}

    /// Read-write operation on coordinate `i` of `seq`.
    #[inline]
    fn filter_rw(&mut self, _seq: &mut CoordinateSequence, _i: usize) {}

    /// Reports whether application of this filter can terminate early.
    fn is_done(&self) -> bool;

    /// Reports whether execution of this filter may have modified geometry coordinates.
    fn is_geometry_changed(&self) -> bool;
}

/// A [`CoordinateFilter`] that collects every visited coordinate into a `Vec<Coordinate>`.
///
/// Mirrors `geos::util::CoordinateArrayFilter`, storing owned [`Coordinate`] values
/// safely across all four coordinate types (`XY`, `XYZ`, `XYM`, `XYZM`).
#[derive(Debug, Clone, Default)]
pub struct CoordinateArrayFilter {
    pts: Vec<Coordinate>,
}

impl CoordinateArrayFilter {
    /// Creates an empty [`CoordinateArrayFilter`].
    #[inline]
    pub fn new() -> Self {
        Self { pts: Vec::new() }
    }

    /// Creates a [`CoordinateArrayFilter`] with pre-allocated capacity.
    #[inline]
    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            pts: Vec::with_capacity(capacity),
        }
    }

    /// Returns the collected coordinates.
    #[inline]
    pub fn coords(&self) -> &[Coordinate] {
        &self.pts
    }

    /// Consumes this filter and returns the collected coordinates.
    #[inline]
    pub fn into_coords(self) -> Vec<Coordinate> {
        self.pts
    }

    /// Returns the number of collected coordinates.
    #[inline]
    pub fn len(&self) -> usize {
        self.pts.len()
    }

    /// Returns `true` if no coordinates have been collected.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.pts.is_empty()
    }

    #[inline]
    fn push_coord(&mut self, coord: &impl Coord) {
        self.pts.push(coord.to_xyz());
    }
}

impl CoordinateFilter for CoordinateArrayFilter {
    #[inline]
    fn filter_xy(&mut self, coord: &CoordinateXY) {
        self.push_coord(coord);
    }

    #[inline]
    fn filter_xyz(&mut self, coord: &Coordinate) {
        self.push_coord(coord);
    }

    #[inline]
    fn filter_xym(&mut self, coord: &CoordinateXYM) {
        self.push_coord(coord);
    }

    #[inline]
    fn filter_xyzm(&mut self, coord: &CoordinateXYZM) {
        self.push_coord(coord);
    }
}

/// A [`CoordinateFilter`] that collects unique coordinates (by 2D `(x, y)` equality)
/// in first-seen order, optionally stopping early once more than `max_unique` unique
/// coordinates have been seen.
///
/// Mirrors `geos::util::UniqueCoordinateArrayFilter`.
#[derive(Debug, Clone, Default)]
pub struct UniqueCoordinateArrayFilter {
    pts: Vec<Coordinate>,
    uniq_pts: BTreeSet<CoordKey2D>,
    max_unique: Option<usize>,
    done: bool,
}

impl UniqueCoordinateArrayFilter {
    /// Creates a [`UniqueCoordinateArrayFilter`] with no unique-count limit.
    #[inline]
    pub fn new() -> Self {
        Self {
            pts: Vec::new(),
            uniq_pts: BTreeSet::new(),
            max_unique: None,
            done: false,
        }
    }

    /// Creates a [`UniqueCoordinateArrayFilter`] that sets `is_done() == true` once
    /// strictly more than `max_unique` unique coordinates have been collected
    /// (matching GEOS C++ `uniqPts.size() > maxUnique`).
    #[inline]
    pub fn with_max_unique(max_unique: usize) -> Self {
        Self {
            pts: Vec::new(),
            uniq_pts: BTreeSet::new(),
            max_unique: Some(max_unique),
            done: false,
        }
    }

    /// Returns the collected unique coordinates in first-seen order.
    #[inline]
    pub fn coords(&self) -> &[Coordinate] {
        &self.pts
    }

    /// Consumes this filter and returns the collected unique coordinates.
    #[inline]
    pub fn into_coords(self) -> Vec<Coordinate> {
        self.pts
    }

    /// Returns the number of unique coordinates collected.
    #[inline]
    pub fn len(&self) -> usize {
        self.pts.len()
    }

    /// Returns `true` if no coordinates have been collected.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.pts.is_empty()
    }

    #[inline]
    fn push_unique(&mut self, coord: &impl Coord) {
        let key = CoordKey2D::from_coord(coord);
        if self.uniq_pts.insert(key) {
            self.pts.push(coord.to_xyz());
        }
        if let Some(limit) = self.max_unique {
            if self.uniq_pts.len() > limit {
                self.done = true;
            }
        }
    }
}

impl CoordinateFilter for UniqueCoordinateArrayFilter {
    #[inline]
    fn is_done(&self) -> bool {
        self.done
    }

    #[inline]
    fn filter_xy(&mut self, coord: &CoordinateXY) {
        self.push_unique(coord);
    }

    #[inline]
    fn filter_xyz(&mut self, coord: &Coordinate) {
        self.push_unique(coord);
    }

    #[inline]
    fn filter_xym(&mut self, coord: &CoordinateXYM) {
        self.push_unique(coord);
    }

    #[inline]
    fn filter_xyzm(&mut self, coord: &CoordinateXYZM) {
        self.push_unique(coord);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coordinate_array_filter_collects_all_types() {
        let seq_xy = CoordinateSequence::from_xy(&[
            CoordinateXY::new(1.0, 2.0),
            CoordinateXY::new(3.0, 4.0),
        ]);
        let seq_xyz = CoordinateSequence::from_xyz(&[Coordinate::new_xyz(5.0, 6.0, 7.0)]);
        let seq_xym = CoordinateSequence::from_xym(&[CoordinateXYM::new(8.0, 9.0, 10.0)]);
        let seq_xyzm =
            CoordinateSequence::from_xyzm(&[CoordinateXYZM::new(11.0, 12.0, 13.0, 14.0)]);

        let mut filter = CoordinateArrayFilter::new();
        seq_xy.apply_ro(&mut filter);
        seq_xyz.apply_ro(&mut filter);
        seq_xym.apply_ro(&mut filter);
        seq_xyzm.apply_ro(&mut filter);

        assert_eq!(filter.len(), 5);
        assert!(filter.coords()[0].z.is_nan());
        assert_eq!(filter.coords()[2].z, 7.0);
        assert!(filter.coords()[3].z.is_nan());
        assert_eq!(filter.coords()[4].z, 13.0);
    }

    #[test]
    fn unique_coordinate_array_filter_deduplicates_and_stops_after_max_unique() {
        let seq = CoordinateSequence::from_xyz(&[
            Coordinate::new_xyz(1.0, 2.0, 10.0),
            Coordinate::new_xyz(1.0, 2.0, 20.0), // duplicate in 2D
            Coordinate::new_xyz(3.0, 4.0, 30.0),
            Coordinate::new_xyz(5.0, 6.0, 40.0),
            Coordinate::new_xyz(7.0, 8.0, 50.0),
        ]);

        let mut all_unique = UniqueCoordinateArrayFilter::new();
        seq.apply_ro(&mut all_unique);
        assert!(!all_unique.is_done());
        assert_eq!(all_unique.len(), 4);
        // Preserves first-seen Z value
        assert_eq!(all_unique.coords()[0].z, 10.0);
        assert_eq!(all_unique.coords()[1], Coordinate::new(3.0, 4.0));

        // max_unique = 2 stops when uniq_pts.len() > 2 (i.e. at 3 unique points)
        let mut bounded = UniqueCoordinateArrayFilter::with_max_unique(2);
        seq.apply_ro(&mut bounded);
        assert!(bounded.is_done());
        assert_eq!(bounded.len(), 3);
        assert_eq!(bounded.coords()[2], Coordinate::new(5.0, 6.0));
    }

    #[test]
    fn coordinate_mutator_preserves_higher_dimensions() {
        let mut seq = CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(1.0, 2.0, 3.0, 4.0),
            CoordinateXYZM::new(5.0, 6.0, 7.0, 8.0),
        ]);
        let mut shift = FnCoordinateMutator(|c: &mut CoordinateXY| {
            c.x += 10.0;
            c.y -= 1.0;
        });
        seq.apply_rw(&mut shift);

        assert!(seq
            .get_xyzm(0)
            .equals_4d(&CoordinateXYZM::new(11.0, 1.0, 3.0, 4.0)));
        assert!(seq
            .get_xyzm(1)
            .equals_4d(&CoordinateXYZM::new(15.0, 5.0, 7.0, 8.0)));
    }

    #[test]
    fn inspector_and_mutator_adapters() {
        struct SumAll {
            sum_x: f64,
            has_z_count: usize,
        }
        impl GenericCoordinateInspector for SumAll {
            fn inspect<C: Coord>(&mut self, coord: &C) {
                self.sum_x += coord.x();
                if C::HAS_Z {
                    self.has_z_count += 1;
                }
            }
        }

        let seq_xy = CoordinateSequence::from_xy(&[CoordinateXY::new(2.0, 0.0)]);
        let seq_xyz = CoordinateSequence::from_xyz(&[Coordinate::new_xyz(3.0, 0.0, 9.0)]);
        let mut adapter = InspectorAdapter(SumAll {
            sum_x: 0.0,
            has_z_count: 0,
        });
        seq_xy.apply_ro(&mut adapter);
        seq_xyz.apply_ro(&mut adapter);
        assert_eq!(adapter.0.sum_x, 5.0);
        assert_eq!(adapter.0.has_z_count, 1);

        struct ScaleAll(f64);
        impl GenericCoordinateMutator for ScaleAll {
            fn mutate<C: Coord>(&mut self, coord: &mut C) {
                coord.set_x(coord.x() * self.0);
                coord.set_y(coord.y() * self.0);
                if C::HAS_Z {
                    coord.set_z(coord.z() * self.0);
                }
            }
        }
        let mut seq_xyz_mut = CoordinateSequence::from_xyz(&[Coordinate::new_xyz(2.0, 3.0, 4.0)]);
        let mut mut_adapter = MutatorAdapter(ScaleAll(2.0));
        seq_xyz_mut.apply_rw(&mut mut_adapter);
        assert!(seq_xyz_mut
            .get_xyz(0)
            .equals_3d(&Coordinate::new_xyz(4.0, 6.0, 8.0)));
    }

    #[test]
    fn coordinate_sequence_filter_short_circuits() {
        struct FindX {
            target: f64,
            found: Option<usize>,
            visited: usize,
        }
        impl CoordinateSequenceFilter for FindX {
            fn filter_ro(&mut self, seq: &CoordinateSequence, i: usize) {
                self.visited += 1;
                if seq.get_x(i) == self.target {
                    self.found = Some(i);
                }
            }
            fn is_done(&self) -> bool {
                self.found.is_some()
            }
            fn is_geometry_changed(&self) -> bool {
                false
            }
        }

        let seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(2.0, 0.0),
            CoordinateXY::new(3.0, 0.0),
            CoordinateXY::new(4.0, 0.0),
        ]);
        let mut finder = FindX {
            target: 2.0,
            found: None,
            visited: 0,
        };
        seq.apply_seq_ro(&mut finder);
        assert_eq!(finder.found, Some(1));
        assert_eq!(finder.visited, 2);
    }
}

//! Homogeneous and heterogeneous geometry collections matching GEOS 3.15.1:
//! - [`MultiPoint`] (`MultiPoint.h`, `MultiPoint.cpp`)
//! - [`MultiLineString`] (`MultiLineString.h`, `MultiLineString.cpp`)
//! - [`MultiPolygon`] (`MultiPolygon.h`, `MultiPolygon.cpp`)
//! - [`GeometryCollection`] (`GeometryCollection.h`, `GeometryCollection.cpp`)

use std::cmp::Ordering;
use std::collections::BTreeMap;

use crate::core::{
    BoundaryNodeRule, Coord, CoordKey2D, CoordinateFilter, CoordinateMutator, CoordinateSequence,
    CoordinateSequenceFilter, CoordinateXY, CoordinateXYZM, CurveToLineParams, Dimension, Envelope,
    GeosError, GeosResult, PrecisionModel,
};

use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{Geometry, GeometryRef, GeometrySortIndex, GeometryTypeId};
use crate::geom::line_string::{point_from_seq_at, LineString};
use crate::geom::point::Point;
use crate::geom::polygon::Polygon;
use crate::geom::type_name::{
    GeometryTypeName, GEOMETRY_COLLECTION_TYPE_NAME, MULTI_LINE_STRING_TYPE_NAME,
    MULTI_POINT_TYPE_NAME, MULTI_POLYGON_TYPE_NAME,
};

/// Cached aggregate properties of a [`GeometryCollection`], computed eagerly on construction
/// and refreshed whenever components change (zero interior mutability; `Send + Sync`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct CollectionFlags {
    has_points: bool,
    has_lines: bool,
    has_polygons: bool,
    has_m: bool,
    has_z: bool,
    has_curves: bool,
    has_curved_types: bool,
}

// ============================================================================
// MultiPoint
// ============================================================================

/// A 0-dimensional collection of [`Point`] geometries (`geos::geom::MultiPoint`).
#[derive(Debug, Clone)]
pub struct MultiPoint {
    geometries: Vec<Point>,
    envelope: Envelope,
    precision_model: PrecisionModel,
    srid: i32,
}

impl MultiPoint {
    /// Constructs a `MultiPoint` from a vector of [`Point`]s, assigning `factory`'s SRID
    /// to all elements (matching GEOS `GeometryCollection` constructor semantics).
    pub fn new(mut geometries: Vec<Point>, factory: &GeometryFactory) -> Self {
        let srid = factory.srid();
        let mut envelope = Envelope::NULL;
        for pt in &mut geometries {
            pt.set_srid(srid);
            envelope.expand_to_include_envelope(pt.envelope_internal());
        }
        Self {
            geometries,
            envelope,
            precision_model: *factory.precision_model(),
            srid,
        }
    }

    /// Constructs a `MultiPoint` from heterogeneous [`Geometry`] elements, returning
    /// [`GeosError::IllegalArgument`] if any element is not a `Point`.
    pub fn from_geometries(geoms: Vec<Geometry>, factory: &GeometryFactory) -> GeosResult<Self> {
        let mut points = Vec::with_capacity(geoms.len());
        for geom in geoms {
            match geom {
                Geometry::Point(pt) => points.push(pt),
                _ => {
                    return Err(GeosError::illegal_argument(
                        "All elements of MultiPoint must be a Point",
                    ));
                }
            }
        }
        Ok(Self::new(points, factory))
    }

    /// Constructs an empty `MultiPoint`.
    pub fn empty(factory: &GeometryFactory) -> Self {
        Self::new(Vec::new(), factory)
    }

    /// Returns the slice of component [`Point`]s.
    #[inline]
    pub fn geometries(&self) -> &[Point] {
        &self.geometries
    }

    /// Returns the `n`-th component [`Point`], or `None` if out of bounds.
    #[inline]
    pub fn geometry_n(&self, n: usize) -> Option<&Point> {
        self.geometries.get(n)
    }

    /// Returns a mutable reference to the `n`-th component [`Point`], or `None` if out of bounds.
    #[inline]
    pub fn geometry_n_mut(&mut self, n: usize) -> Option<&mut Point> {
        self.geometries.get_mut(n)
    }

    /// Returns the number of component points.
    #[inline]
    pub fn num_geometries(&self) -> usize {
        self.geometries.len()
    }

    /// Releases and returns the component points, leaving this `MultiPoint` empty.
    pub fn release_geometries(&mut self) -> Vec<Point> {
        let ret = std::mem::take(&mut self.geometries);
        self.geometry_changed_action();
        ret
    }

    /// Consumes this `MultiPoint` and returns its component points.
    #[inline]
    pub fn into_geometries(self) -> Vec<Point> {
        self.geometries
    }

    /// Iterates over component [`Point`] references.
    #[inline]
    pub fn iter(&self) -> std::slice::Iter<'_, Point> {
        self.geometries.iter()
    }

    /// Returns the 2D coordinate of the `n`-th point, or `None` if out of bounds or empty.
    #[inline]
    pub fn coordinate_n(&self, n: usize) -> Option<CoordinateXY> {
        self.geometries.get(n).and_then(Point::coordinate)
    }

    /// Returns the first non-empty point's 2D coordinate, or `None` if empty.
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.geometries.iter().find_map(Point::coordinate)
    }

    /// Collects all coordinates of all component points into a [`CoordinateSequence`].
    pub fn coordinates(&self) -> CoordinateSequence {
        let mut seq =
            CoordinateSequence::with_zm_capacity(self.num_points(), self.has_z(), self.has_m());
        for pt in &self.geometries {
            seq.append(pt.coordinates_ro());
        }
        seq
    }

    /// Returns the total number of vertices across all component points.
    pub fn num_points(&self) -> usize {
        self.geometries.iter().map(Point::num_points).sum()
    }

    /// Returns `true` if there are no non-empty points in this `MultiPoint`.
    pub fn is_empty(&self) -> bool {
        self.geometries.iter().all(Point::is_empty)
    }

    /// Returns [`Dimension::P`] (`0`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        Dimension::P
    }

    /// Returns `true` iff `d == Dimension::P`.
    #[inline]
    pub const fn has_dimension(&self, d: Dimension) -> bool {
        matches!(d, Dimension::P)
    }

    /// Returns `true` iff `d == Dimension::P`.
    #[inline]
    pub const fn is_dimension_strict(&self, d: Dimension) -> bool {
        matches!(d, Dimension::P)
    }

    /// Returns [`Dimension::False`] (`-1`).
    #[inline]
    pub const fn boundary_dimension(&self) -> Dimension {
        Dimension::False
    }

    /// Returns the maximum coordinate dimension (`2`, `3`, or `4`) across components (`2` if empty).
    pub fn coordinate_dimension(&self) -> u8 {
        self.geometries
            .iter()
            .map(Point::coordinate_dimension)
            .fold(2, u8::max)
    }

    /// Returns `true` if any component point has Z ordinates.
    pub fn has_z(&self) -> bool {
        self.geometries.iter().any(Point::has_z)
    }

    /// Returns `true` if any component point has M ordinates.
    pub fn has_m(&self) -> bool {
        self.geometries.iter().any(Point::has_m)
    }

    /// Returns `"MultiPoint"`.
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        MULTI_POINT_TYPE_NAME
    }

    /// Returns [`GeometryTypeId::MultiPoint`].
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        GeometryTypeId::MultiPoint
    }

    /// Returns [`GeometrySortIndex::MultiPoint`].
    #[inline]
    pub const fn sort_index(&self) -> GeometrySortIndex {
        GeometrySortIndex::MultiPoint
    }

    /// Returns the cached bounding [`Envelope`] (null if empty).
    #[inline]
    pub const fn envelope_internal(&self) -> &Envelope {
        &self.envelope
    }

    /// Returns the bounding box as a [`Geometry`].
    pub fn envelope(&self) -> Geometry {
        self.factory().to_geometry(&self.envelope)
    }

    /// Returns the boundary: an empty `GeometryCollection`.
    pub fn boundary(&self) -> Geometry {
        Geometry::GeometryCollection(self.factory().create_empty_geometry_collection())
    }

    /// Returns `0.0`.
    #[inline]
    pub const fn area(&self) -> f64 {
        0.0
    }

    /// Returns `0.0`.
    #[inline]
    pub const fn length(&self) -> f64 {
        0.0
    }

    /// Returns the SRID of this `MultiPoint`.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.srid
    }

    /// Sets the SRID of this `MultiPoint` and all component points.
    pub fn set_srid(&mut self, srid: i32) {
        self.srid = srid;
        for pt in &mut self.geometries {
            pt.set_srid(srid);
        }
    }

    /// Returns the [`PrecisionModel`] associated with this `MultiPoint`.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.precision_model
    }

    /// Returns a [`GeometryFactory`] matching this `MultiPoint`'s precision model and SRID.
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        GeometryFactory::with_precision_and_srid(self.precision_model, self.srid)
    }

    /// Returns a clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        let geoms = self
            .geometries
            .iter()
            .map(|p| p.with_factory(factory))
            .collect();
        Self::new(geoms, factory)
    }

    /// Normalizes this `MultiPoint` in place, sorting component points in descending order
    /// (`a.compare_to(b) > 0`, matching GEOS `GeometryCollection::normalize()`).
    pub fn normalize(&mut self) {
        for pt in &mut self.geometries {
            pt.normalize();
        }
        self.geometries.sort_by(|a, b| b.cmp_geom(a));
    }

    /// Returns a reversed copy of this `MultiPoint` (matches GEOS `MultiPoint::reverseImpl`: clone).
    #[inline]
    pub fn reverse(&self) -> Self {
        self.clone()
    }

    /// Tests 2D structural equality within `tolerance` against another `MultiPoint`.
    pub fn equals_exact(&self, other: &Self, tolerance: f64) -> bool {
        if self.geometries.len() != other.geometries.len() {
            return false;
        }
        self.geometries
            .iter()
            .zip(other.geometries.iter())
            .all(|(a, b)| a.equals_exact(b, tolerance))
    }

    /// Tests strict equality across all active dimensions (X, Y, Z, M, with `NaN == NaN`).
    pub fn equals_identical(&self, other: &Self) -> bool {
        if self.geometries.len() != other.geometries.len() {
            return false;
        }
        if self.envelope != other.envelope {
            return false;
        }
        self.geometries
            .iter()
            .zip(other.geometries.iter())
            .all(|(a, b)| a.equals_identical(b))
    }

    /// Compares this `MultiPoint` to another (`-1`, `0`, or `1`).
    pub fn compare_to(&self, other: &Self) -> i32 {
        match self.cmp_geom(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares this `MultiPoint` to another returning a total [`Ordering`].
    pub fn cmp_geom(&self, other: &Self) -> Ordering {
        if self.is_empty() && other.is_empty() {
            return Ordering::Equal;
        }
        if self.is_empty() {
            return Ordering::Less;
        }
        if other.is_empty() {
            return Ordering::Greater;
        }
        compare_slice(&self.geometries, &other.geometries, Point::cmp_geom)
    }

    /// Applies a read-only [`CoordinateFilter`] to all component points.
    pub fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        for pt in &self.geometries {
            if filter.is_done() {
                break;
            }
            pt.apply_ro(filter);
        }
    }

    /// Applies a read-write [`CoordinateMutator`] to all component points and refreshes the envelope.
    pub fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        for pt in &mut self.geometries {
            if filter.is_done() {
                break;
            }
            pt.apply_rw(filter);
        }
        self.geometry_changed_action();
    }

    /// Visits all component points' [`CoordinateSequence`]s mutably and refreshes the envelope.
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        for pt in &mut self.geometries {
            pt.visit_sequences_mut(f);
        }
        self.geometry_changed_action();
    }

    /// Applies a read-only [`CoordinateSequenceFilter`] to all component points.
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        for pt in &self.geometries {
            pt.apply_sequence_ro(filter);
            if filter.is_done() {
                break;
            }
        }
    }

    /// Applies a read-write [`CoordinateSequenceFilter`] to all component points.
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        for pt in &mut self.geometries {
            pt.apply_sequence_rw(filter);
            if filter.is_done() {
                break;
            }
        }
        if filter.is_geometry_changed() {
            self.geometry_changed();
        }
    }

    /// Recomputes cached state across this collection and all component points.
    pub fn geometry_changed(&mut self) {
        for pt in &mut self.geometries {
            pt.geometry_changed();
        }
        self.geometry_changed_action();
    }

    /// Recomputes this collection's cached envelope from its component envelopes.
    pub fn geometry_changed_action(&mut self) {
        let mut env = Envelope::NULL;
        for pt in &self.geometries {
            env.expand_to_include_envelope(pt.envelope_internal());
        }
        self.envelope = env;
    }
}

impl<'a> IntoIterator for &'a MultiPoint {
    type Item = &'a Point;
    type IntoIter = std::slice::Iter<'a, Point>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl IntoIterator for MultiPoint {
    type Item = Point;
    type IntoIter = std::vec::IntoIter<Point>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.geometries.into_iter()
    }
}

impl GeometryTypeName for MultiPoint {
    const NAME: &'static str = MULTI_POINT_TYPE_NAME;
}

// ============================================================================
// MultiLineString
// ============================================================================

/// A 1-dimensional collection of [`LineString`] geometries (`geos::geom::MultiLineString`).
#[derive(Debug, Clone)]
pub struct MultiLineString {
    geometries: Vec<LineString>,
    envelope: Envelope,
    precision_model: PrecisionModel,
    srid: i32,
}

impl MultiLineString {
    /// Constructs a `MultiLineString` from a vector of [`LineString`]s, assigning `factory`'s SRID
    /// to all elements.
    pub fn new(mut geometries: Vec<LineString>, factory: &GeometryFactory) -> Self {
        let srid = factory.srid();
        let mut envelope = Envelope::NULL;
        for ls in &mut geometries {
            ls.set_srid(srid);
            envelope.expand_to_include_envelope(ls.envelope_internal());
        }
        Self {
            geometries,
            envelope,
            precision_model: *factory.precision_model(),
            srid,
        }
    }

    /// Constructs a `MultiLineString` from heterogeneous [`Geometry`] elements.
    ///
    /// Accepts `LineString` and `LinearRing` (converting `LinearRing` into `LineString`, matching
    /// GEOS `MultiLineString(vector<unique_ptr<Geometry>>)`), returning [`GeosError::IllegalArgument`]
    /// for any other geometry type.
    pub fn from_geometries(geoms: Vec<Geometry>, factory: &GeometryFactory) -> GeosResult<Self> {
        let mut lines = Vec::with_capacity(geoms.len());
        for geom in geoms {
            match geom {
                Geometry::LineString(ls) => lines.push(ls),
                Geometry::LinearRing(lr) => lines.push(lr.into_line_string()),
                _ => {
                    return Err(GeosError::illegal_argument(
                        "All elements of MultiLineString must be a LineString",
                    ));
                }
            }
        }
        Ok(Self::new(lines, factory))
    }

    /// Constructs an empty `MultiLineString`.
    pub fn empty(factory: &GeometryFactory) -> Self {
        Self::new(Vec::new(), factory)
    }

    /// Returns the slice of component [`LineString`]s.
    #[inline]
    pub fn geometries(&self) -> &[LineString] {
        &self.geometries
    }

    /// Returns the `n`-th component [`LineString`], or `None` if out of bounds.
    #[inline]
    pub fn geometry_n(&self, n: usize) -> Option<&LineString> {
        self.geometries.get(n)
    }

    /// Returns a mutable reference to the `n`-th component [`LineString`], or `None` if out of bounds.
    #[inline]
    pub fn geometry_n_mut(&mut self, n: usize) -> Option<&mut LineString> {
        self.geometries.get_mut(n)
    }

    /// Returns the number of component linestrings.
    #[inline]
    pub fn num_geometries(&self) -> usize {
        self.geometries.len()
    }

    /// Releases and returns the component linestrings, leaving this `MultiLineString` empty.
    pub fn release_geometries(&mut self) -> Vec<LineString> {
        let ret = std::mem::take(&mut self.geometries);
        self.geometry_changed_action();
        ret
    }

    /// Consumes this `MultiLineString` and returns its component linestrings.
    #[inline]
    pub fn into_geometries(self) -> Vec<LineString> {
        self.geometries
    }

    /// Iterates over component [`LineString`] references.
    #[inline]
    pub fn iter(&self) -> std::slice::Iter<'_, LineString> {
        self.geometries.iter()
    }

    /// Returns `true` if this `MultiLineString` is non-empty and every component linestring is closed.
    pub fn is_closed(&self) -> bool {
        if self.is_empty() {
            return false;
        }
        self.geometries.iter().all(LineString::is_closed)
    }

    /// Returns the first non-empty component's first 2D coordinate, or `None` if empty.
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.geometries.iter().find_map(LineString::coordinate)
    }

    /// Collects all coordinates of all component linestrings into a [`CoordinateSequence`].
    pub fn coordinates(&self) -> CoordinateSequence {
        let mut seq =
            CoordinateSequence::with_zm_capacity(self.num_points(), self.has_z(), self.has_m());
        for ls in &self.geometries {
            seq.append(ls.coordinates_ro());
        }
        seq
    }

    /// Returns the total number of vertices across all component linestrings.
    pub fn num_points(&self) -> usize {
        self.geometries.iter().map(LineString::num_points).sum()
    }

    /// Returns `true` if all component linestrings are empty (or there are none).
    pub fn is_empty(&self) -> bool {
        self.geometries.iter().all(LineString::is_empty)
    }

    /// Returns [`Dimension::L`] (`1`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        Dimension::L
    }

    /// Returns `true` iff `d == Dimension::L`.
    #[inline]
    pub const fn has_dimension(&self, d: Dimension) -> bool {
        matches!(d, Dimension::L)
    }

    /// Returns `true` iff `d == Dimension::L`.
    #[inline]
    pub const fn is_dimension_strict(&self, d: Dimension) -> bool {
        matches!(d, Dimension::L)
    }

    /// Returns [`Dimension::False`] if closed, or [`Dimension::P`] (`0`) otherwise (including when empty).
    #[inline]
    pub fn boundary_dimension(&self) -> Dimension {
        if self.is_closed() {
            Dimension::False
        } else {
            Dimension::P
        }
    }

    /// Returns the maximum coordinate dimension (`2`, `3`, or `4`) across components (`2` if empty).
    pub fn coordinate_dimension(&self) -> u8 {
        self.geometries
            .iter()
            .map(LineString::coordinate_dimension)
            .fold(2, u8::max)
    }

    /// Returns `true` if any component linestring has Z ordinates.
    pub fn has_z(&self) -> bool {
        self.geometries.iter().any(LineString::has_z)
    }

    /// Returns `true` if any component linestring has M ordinates.
    pub fn has_m(&self) -> bool {
        self.geometries.iter().any(LineString::has_m)
    }

    /// Returns `"MultiLineString"`.
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        MULTI_LINE_STRING_TYPE_NAME
    }

    /// Returns [`GeometryTypeId::MultiLineString`].
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        GeometryTypeId::MultiLineString
    }

    /// Returns [`GeometrySortIndex::MultiLineString`].
    #[inline]
    pub const fn sort_index(&self) -> GeometrySortIndex {
        GeometrySortIndex::MultiLineString
    }

    /// Returns the cached bounding [`Envelope`] (null if empty).
    #[inline]
    pub const fn envelope_internal(&self) -> &Envelope {
        &self.envelope
    }

    /// Returns the bounding box as a [`Geometry`].
    pub fn envelope(&self) -> Geometry {
        self.factory().to_geometry(&self.envelope)
    }

    /// Returns the boundary under the default OGC SFS (Mod-2) rule.
    pub fn boundary(&self) -> Geometry {
        self.boundary_with_rule(BoundaryNodeRule::OGC_SFS)
    }

    /// Returns the boundary under `rule`, matching `BoundaryOp::boundaryMultiCurve`.
    pub fn boundary_with_rule(&self, rule: BoundaryNodeRule) -> Geometry {
        let factory = self.factory();
        if self.is_empty() {
            return Geometry::MultiPoint(factory.create_empty_multi_point());
        }

        let mut endpoint_map: BTreeMap<CoordKey2D, (CoordinateXYZM, i32)> = BTreeMap::new();
        for line in &self.geometries {
            let seq = line.coordinates_ro();
            if seq.is_empty() {
                continue;
            }
            let start = seq.get_xyzm(0);
            let end = seq.get_xyzm(seq.len() - 1);
            endpoint_map
                .entry(start.key_2d())
                .and_modify(|e| e.1 += 1)
                .or_insert((start, 1));
            endpoint_map
                .entry(end.key_2d())
                .and_modify(|e| e.1 += 1)
                .or_insert((end, 1));
        }

        let mut bdy_pts = CoordinateSequence::with_zm(0, self.has_z(), self.has_m());
        for (_, (coord, valence)) in endpoint_map {
            if rule.is_in_boundary(valence) {
                bdy_pts.push(coord);
            }
        }

        if bdy_pts.len() == 1 {
            return Geometry::Point(point_from_seq_at(&bdy_pts, 0, &factory));
        }

        Geometry::MultiPoint(factory.create_multi_point_from_sequence(&bdy_pts))
    }

    /// Returns `0.0`.
    #[inline]
    pub const fn area(&self) -> f64 {
        0.0
    }

    /// Returns the total 2D Euclidean length of all component linestrings.
    pub fn length(&self) -> f64 {
        self.geometries.iter().map(LineString::length).sum()
    }

    /// Returns the SRID of this `MultiLineString`.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.srid
    }

    /// Sets the SRID of this `MultiLineString` and all component linestrings.
    pub fn set_srid(&mut self, srid: i32) {
        self.srid = srid;
        for ls in &mut self.geometries {
            ls.set_srid(srid);
        }
    }

    /// Returns the [`PrecisionModel`] associated with this `MultiLineString`.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.precision_model
    }

    /// Returns a [`GeometryFactory`] matching this `MultiLineString`'s precision model and SRID.
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        GeometryFactory::with_precision_and_srid(self.precision_model, self.srid)
    }

    /// Returns a clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        let geoms = self
            .geometries
            .iter()
            .map(|ls| ls.with_factory(factory))
            .collect();
        Self::new(geoms, factory)
    }

    /// Normalizes each component linestring and sorts components in descending order.
    pub fn normalize(&mut self) {
        for ls in &mut self.geometries {
            ls.normalize();
        }
        self.geometries.sort_by(|a, b| b.cmp_geom(a));
    }

    /// Returns a new `MultiLineString` with every component linestring reversed
    /// (preserving component order, matching `MultiLineString::reverseImpl`).
    pub fn reverse(&self) -> Self {
        if self.is_empty() {
            return self.clone();
        }
        let reversed = self.geometries.iter().map(LineString::reverse).collect();
        Self {
            geometries: reversed,
            envelope: self.envelope,
            precision_model: self.precision_model,
            srid: self.srid,
        }
    }

    /// Tests 2D structural equality within `tolerance` against another `MultiLineString`.
    pub fn equals_exact(&self, other: &Self, tolerance: f64) -> bool {
        if self.geometries.len() != other.geometries.len() {
            return false;
        }
        self.geometries
            .iter()
            .zip(other.geometries.iter())
            .all(|(a, b)| a.equals_exact(b, tolerance))
    }

    /// Tests strict equality across all active dimensions (X, Y, Z, M, with `NaN == NaN`).
    pub fn equals_identical(&self, other: &Self) -> bool {
        if self.geometries.len() != other.geometries.len() {
            return false;
        }
        if self.envelope != other.envelope {
            return false;
        }
        self.geometries
            .iter()
            .zip(other.geometries.iter())
            .all(|(a, b)| a.equals_identical(b))
    }

    /// Compares this `MultiLineString` to another (`-1`, `0`, or `1`).
    pub fn compare_to(&self, other: &Self) -> i32 {
        match self.cmp_geom(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares this `MultiLineString` to another returning a total [`Ordering`].
    pub fn cmp_geom(&self, other: &Self) -> Ordering {
        if self.is_empty() && other.is_empty() {
            return Ordering::Equal;
        }
        if self.is_empty() {
            return Ordering::Less;
        }
        if other.is_empty() {
            return Ordering::Greater;
        }
        compare_slice(&self.geometries, &other.geometries, LineString::cmp_geom)
    }

    /// Applies a read-only [`CoordinateFilter`] to all component linestrings.
    pub fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        for ls in &self.geometries {
            if filter.is_done() {
                break;
            }
            ls.apply_ro(filter);
        }
    }

    /// Applies a read-write [`CoordinateMutator`] to all component linestrings and refreshes the envelope.
    pub fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        for ls in &mut self.geometries {
            if filter.is_done() {
                break;
            }
            ls.apply_rw(filter);
        }
        self.geometry_changed_action();
    }

    /// Visits all component linestrings' [`CoordinateSequence`]s mutably and refreshes the envelope.
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        for ls in &mut self.geometries {
            ls.visit_sequences_mut(f);
        }
        self.geometry_changed_action();
    }

    /// Applies a read-only [`CoordinateSequenceFilter`] to all component linestrings.
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        for ls in &self.geometries {
            ls.apply_sequence_ro(filter);
            if filter.is_done() {
                break;
            }
        }
    }

    /// Applies a read-write [`CoordinateSequenceFilter`] to all component linestrings.
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        for ls in &mut self.geometries {
            ls.apply_sequence_rw(filter);
            if filter.is_done() {
                break;
            }
        }
        if filter.is_geometry_changed() {
            self.geometry_changed();
        }
    }

    /// Recomputes cached state across this collection and all component linestrings.
    pub fn geometry_changed(&mut self) {
        for ls in &mut self.geometries {
            ls.geometry_changed();
        }
        self.geometry_changed_action();
    }

    /// Recomputes this collection's cached envelope from its component envelopes.
    pub fn geometry_changed_action(&mut self) {
        let mut env = Envelope::NULL;
        for ls in &self.geometries {
            env.expand_to_include_envelope(ls.envelope_internal());
        }
        self.envelope = env;
    }
}

impl<'a> IntoIterator for &'a MultiLineString {
    type Item = &'a LineString;
    type IntoIter = std::slice::Iter<'a, LineString>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl IntoIterator for MultiLineString {
    type Item = LineString;
    type IntoIter = std::vec::IntoIter<LineString>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.geometries.into_iter()
    }
}

impl GeometryTypeName for MultiLineString {
    const NAME: &'static str = MULTI_LINE_STRING_TYPE_NAME;
}

// ============================================================================
// MultiPolygon
// ============================================================================

/// A 2-dimensional collection of [`Polygon`] geometries (`geos::geom::MultiPolygon`).
#[derive(Debug, Clone)]
pub struct MultiPolygon {
    geometries: Vec<Polygon>,
    envelope: Envelope,
    precision_model: PrecisionModel,
    srid: i32,
}

impl MultiPolygon {
    /// Constructs a `MultiPolygon` from a vector of [`Polygon`]s, assigning `factory`'s SRID
    /// to all elements.
    pub fn new(mut geometries: Vec<Polygon>, factory: &GeometryFactory) -> Self {
        let srid = factory.srid();
        let mut envelope = Envelope::NULL;
        for poly in &mut geometries {
            poly.set_srid(srid);
            envelope.expand_to_include_envelope(poly.envelope_internal());
        }
        Self {
            geometries,
            envelope,
            precision_model: *factory.precision_model(),
            srid,
        }
    }

    /// Constructs a `MultiPolygon` from heterogeneous [`Geometry`] elements, returning
    /// [`GeosError::IllegalArgument`] if any element is not a `Polygon`.
    pub fn from_geometries(geoms: Vec<Geometry>, factory: &GeometryFactory) -> GeosResult<Self> {
        let mut polys = Vec::with_capacity(geoms.len());
        for geom in geoms {
            match geom {
                Geometry::Polygon(p) => polys.push(p),
                _ => {
                    return Err(GeosError::illegal_argument(
                        "All elements of MultiPolygon must be a Polygon",
                    ));
                }
            }
        }
        Ok(Self::new(polys, factory))
    }

    /// Constructs an empty `MultiPolygon`.
    pub fn empty(factory: &GeometryFactory) -> Self {
        Self::new(Vec::new(), factory)
    }

    /// Returns the slice of component [`Polygon`]s.
    #[inline]
    pub fn geometries(&self) -> &[Polygon] {
        &self.geometries
    }

    /// Returns the `n`-th component [`Polygon`], or `None` if out of bounds.
    #[inline]
    pub fn geometry_n(&self, n: usize) -> Option<&Polygon> {
        self.geometries.get(n)
    }

    /// Returns a mutable reference to the `n`-th component [`Polygon`], or `None` if out of bounds.
    #[inline]
    pub fn geometry_n_mut(&mut self, n: usize) -> Option<&mut Polygon> {
        self.geometries.get_mut(n)
    }

    /// Returns the number of component polygons.
    #[inline]
    pub fn num_geometries(&self) -> usize {
        self.geometries.len()
    }

    /// Releases and returns the component polygons, leaving this `MultiPolygon` empty.
    pub fn release_geometries(&mut self) -> Vec<Polygon> {
        let ret = std::mem::take(&mut self.geometries);
        self.geometry_changed_action();
        ret
    }

    /// Consumes this `MultiPolygon` and returns its component polygons.
    #[inline]
    pub fn into_geometries(self) -> Vec<Polygon> {
        self.geometries
    }

    /// Iterates over component [`Polygon`] references.
    #[inline]
    pub fn iter(&self) -> std::slice::Iter<'_, Polygon> {
        self.geometries.iter()
    }

    /// Returns the first non-empty component's first 2D coordinate, or `None` if empty.
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.geometries.iter().find_map(Polygon::coordinate)
    }

    /// Collects all coordinates of all component polygons into a [`CoordinateSequence`].
    pub fn coordinates(&self) -> CoordinateSequence {
        let mut seq =
            CoordinateSequence::with_zm_capacity(self.num_points(), self.has_z(), self.has_m());
        for poly in &self.geometries {
            if !poly.is_empty() {
                seq.append(poly.exterior_ring().coordinates_ro());
                for hole in poly.interior_rings() {
                    seq.append(hole.coordinates_ro());
                }
            }
        }
        seq
    }

    /// Returns the total number of vertices across all component polygons.
    pub fn num_points(&self) -> usize {
        self.geometries.iter().map(Polygon::num_points).sum()
    }

    /// Returns `true` if all component polygons are empty (or there are none).
    pub fn is_empty(&self) -> bool {
        self.geometries.iter().all(Polygon::is_empty)
    }

    /// Returns [`Dimension::A`] (`2`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        Dimension::A
    }

    /// Returns `true` iff `d == Dimension::A`.
    #[inline]
    pub const fn has_dimension(&self, d: Dimension) -> bool {
        matches!(d, Dimension::A)
    }

    /// Returns `true` iff `d == Dimension::A`.
    #[inline]
    pub const fn is_dimension_strict(&self, d: Dimension) -> bool {
        matches!(d, Dimension::A)
    }

    /// Returns [`Dimension::L`] (`1`).
    #[inline]
    pub const fn boundary_dimension(&self) -> Dimension {
        Dimension::L
    }

    /// Returns the maximum coordinate dimension (`2`, `3`, or `4`) across components (`2` if empty).
    pub fn coordinate_dimension(&self) -> u8 {
        self.geometries
            .iter()
            .map(Polygon::coordinate_dimension)
            .fold(2, u8::max)
    }

    /// Returns `true` if any component polygon has Z ordinates.
    pub fn has_z(&self) -> bool {
        self.geometries.iter().any(Polygon::has_z)
    }

    /// Returns `true` if any component polygon has M ordinates.
    pub fn has_m(&self) -> bool {
        self.geometries.iter().any(Polygon::has_m)
    }

    /// Returns `"MultiPolygon"`.
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        MULTI_POLYGON_TYPE_NAME
    }

    /// Returns [`GeometryTypeId::MultiPolygon`].
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        GeometryTypeId::MultiPolygon
    }

    /// Returns [`GeometrySortIndex::MultiPolygon`].
    #[inline]
    pub const fn sort_index(&self) -> GeometrySortIndex {
        GeometrySortIndex::MultiPolygon
    }

    /// Returns the cached bounding [`Envelope`] (null if empty).
    #[inline]
    pub const fn envelope_internal(&self) -> &Envelope {
        &self.envelope
    }

    /// Returns the bounding box as a [`Geometry`].
    pub fn envelope(&self) -> Geometry {
        self.factory().to_geometry(&self.envelope)
    }

    /// Returns the boundary: a `MultiLineString` containing all exterior and interior rings
    /// (converted to `LineString`s) of every non-empty component polygon.
    pub fn boundary(&self) -> Geometry {
        let factory = self.factory();
        if self.is_empty() {
            return Geometry::MultiLineString(factory.create_empty_multi_line_string());
        }
        let mut all_rings = Vec::new();
        for poly in &self.geometries {
            if !poly.is_empty() {
                all_rings.push(poly.exterior_ring().to_line_string().with_factory(&factory));
                for hole in poly.interior_rings() {
                    all_rings.push(hole.to_line_string().with_factory(&factory));
                }
            }
        }
        Geometry::MultiLineString(factory.create_multi_line_string(all_rings))
    }

    /// Returns the total 2D planar area of all component polygons.
    pub fn area(&self) -> f64 {
        self.geometries.iter().map(Polygon::area).sum()
    }

    /// Returns the total 2D planar perimeter of all component polygons.
    pub fn length(&self) -> f64 {
        self.geometries.iter().map(Polygon::length).sum()
    }

    /// Returns the SRID of this `MultiPolygon`.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.srid
    }

    /// Sets the SRID of this `MultiPolygon` and all component polygons.
    pub fn set_srid(&mut self, srid: i32) {
        self.srid = srid;
        for poly in &mut self.geometries {
            poly.set_srid(srid);
        }
    }

    /// Returns the [`PrecisionModel`] associated with this `MultiPolygon`.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.precision_model
    }

    /// Returns a [`GeometryFactory`] matching this `MultiPolygon`'s precision model and SRID.
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        GeometryFactory::with_precision_and_srid(self.precision_model, self.srid)
    }

    /// Returns a clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        let geoms = self
            .geometries
            .iter()
            .map(|p| p.with_factory(factory))
            .collect();
        Self::new(geoms, factory)
    }

    /// Normalizes each component polygon and sorts components in descending order.
    pub fn normalize(&mut self) {
        for poly in &mut self.geometries {
            poly.normalize();
        }
        self.geometries.sort_by(|a, b| b.cmp_geom(a));
    }

    /// Returns a new `MultiPolygon` with every component polygon reversed
    /// (preserving component order, matching `MultiPolygon::reverseImpl`).
    pub fn reverse(&self) -> Self {
        if self.is_empty() {
            return self.clone();
        }
        let reversed = self.geometries.iter().map(Polygon::reverse).collect();
        Self {
            geometries: reversed,
            envelope: self.envelope,
            precision_model: self.precision_model,
            srid: self.srid,
        }
    }

    /// Tests 2D structural equality within `tolerance` against another `MultiPolygon`.
    pub fn equals_exact(&self, other: &Self, tolerance: f64) -> bool {
        if self.geometries.len() != other.geometries.len() {
            return false;
        }
        self.geometries
            .iter()
            .zip(other.geometries.iter())
            .all(|(a, b)| a.equals_exact(b, tolerance))
    }

    /// Tests strict equality across all active dimensions (X, Y, Z, M, with `NaN == NaN`).
    pub fn equals_identical(&self, other: &Self) -> bool {
        if self.geometries.len() != other.geometries.len() {
            return false;
        }
        if self.envelope != other.envelope {
            return false;
        }
        self.geometries
            .iter()
            .zip(other.geometries.iter())
            .all(|(a, b)| a.equals_identical(b))
    }

    /// Compares this `MultiPolygon` to another (`-1`, `0`, or `1`).
    pub fn compare_to(&self, other: &Self) -> i32 {
        match self.cmp_geom(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares this `MultiPolygon` to another returning a total [`Ordering`].
    pub fn cmp_geom(&self, other: &Self) -> Ordering {
        if self.is_empty() && other.is_empty() {
            return Ordering::Equal;
        }
        if self.is_empty() {
            return Ordering::Less;
        }
        if other.is_empty() {
            return Ordering::Greater;
        }
        compare_slice(&self.geometries, &other.geometries, Polygon::cmp_geom)
    }

    /// Applies a read-only [`CoordinateFilter`] to all component polygons.
    pub fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        for poly in &self.geometries {
            if filter.is_done() {
                break;
            }
            poly.apply_ro(filter);
        }
    }

    /// Applies a read-write [`CoordinateMutator`] to all component polygons and refreshes the envelope.
    pub fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        for poly in &mut self.geometries {
            if filter.is_done() {
                break;
            }
            poly.apply_rw(filter);
        }
        self.geometry_changed_action();
    }

    /// Visits all component polygons' [`CoordinateSequence`]s mutably and refreshes the envelope.
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        for poly in &mut self.geometries {
            poly.visit_sequences_mut(f);
        }
        self.geometry_changed_action();
    }

    /// Applies a read-only [`CoordinateSequenceFilter`] to all component polygons.
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        for poly in &self.geometries {
            poly.apply_sequence_ro(filter);
            if filter.is_done() {
                break;
            }
        }
    }

    /// Applies a read-write [`CoordinateSequenceFilter`] to all component polygons.
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        for poly in &mut self.geometries {
            poly.apply_sequence_rw(filter);
            if filter.is_done() {
                break;
            }
        }
        if filter.is_geometry_changed() {
            self.geometry_changed();
        }
    }

    /// Recomputes cached state across this collection and all component polygons.
    pub fn geometry_changed(&mut self) {
        for poly in &mut self.geometries {
            poly.geometry_changed();
        }
        self.geometry_changed_action();
    }

    /// Recomputes this collection's cached envelope from its component envelopes.
    pub fn geometry_changed_action(&mut self) {
        let mut env = Envelope::NULL;
        for poly in &self.geometries {
            env.expand_to_include_envelope(poly.envelope_internal());
        }
        self.envelope = env;
    }
}

impl<'a> IntoIterator for &'a MultiPolygon {
    type Item = &'a Polygon;
    type IntoIter = std::slice::Iter<'a, Polygon>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl IntoIterator for MultiPolygon {
    type Item = Polygon;
    type IntoIter = std::vec::IntoIter<Polygon>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.geometries.into_iter()
    }
}

impl GeometryTypeName for MultiPolygon {
    const NAME: &'static str = MULTI_POLYGON_TYPE_NAME;
}

// ============================================================================
// GeometryCollection
// ============================================================================

/// A heterogeneous collection of [`Geometry`] objects (`geos::geom::GeometryCollection`).
#[derive(Debug, Clone)]
pub struct GeometryCollection {
    geometries: Vec<Geometry>,
    flags: CollectionFlags,
    envelope: Envelope,
    precision_model: PrecisionModel,
    srid: i32,
}

impl GeometryCollection {
    /// Constructs a `GeometryCollection` from heterogeneous [`Geometry`] elements,
    /// propagating `factory`'s SRID to all elements and computing cached envelope and flags.
    pub fn new(mut geometries: Vec<Geometry>, factory: &GeometryFactory) -> Self {
        let srid = factory.srid();
        for g in &mut geometries {
            g.set_srid(srid);
        }
        let (envelope, flags) = Self::compute_envelope_and_flags(&geometries);
        Self {
            geometries,
            flags,
            envelope,
            precision_model: *factory.precision_model(),
            srid,
        }
    }

    /// Constructs an empty `GeometryCollection`.
    pub fn empty(factory: &GeometryFactory) -> Self {
        Self {
            geometries: Vec::new(),
            flags: CollectionFlags::default(),
            envelope: Envelope::NULL,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    fn compute_envelope_and_flags(geometries: &[Geometry]) -> (Envelope, CollectionFlags) {
        let mut env = Envelope::NULL;
        let mut flags = CollectionFlags::default();
        for g in geometries {
            env.expand_to_include_envelope(g.envelope_internal());
            flags.has_points |= g.has_dimension(Dimension::P);
            flags.has_lines |= g.has_dimension(Dimension::L);
            flags.has_polygons |= g.has_dimension(Dimension::A);
            flags.has_m |= g.has_m();
            flags.has_z |= g.has_z();
            flags.has_curves |= g.has_curved_components();
            flags.has_curved_types |= g.has_curved_types();
        }
        (env, flags)
    }

    /// Returns the slice of component [`Geometry`] elements.
    #[inline]
    pub fn geometries(&self) -> &[Geometry] {
        &self.geometries
    }

    /// Returns the `n`-th component [`Geometry`], or `None` if out of bounds.
    #[inline]
    pub fn geometry_n(&self, n: usize) -> Option<&Geometry> {
        self.geometries.get(n)
    }

    /// Returns a [`GeometryRef`] to the `n`-th component, or `None` if out of bounds.
    #[inline]
    pub fn geometry_n_ref(&self, n: usize) -> Option<GeometryRef<'_>> {
        self.geometries.get(n).map(Geometry::as_ref)
    }

    /// Returns a mutable reference to the `n`-th component [`Geometry`], or `None` if out of bounds.
    #[inline]
    pub fn geometry_n_mut(&mut self, n: usize) -> Option<&mut Geometry> {
        self.geometries.get_mut(n)
    }

    /// Returns the number of component geometries.
    #[inline]
    pub fn num_geometries(&self) -> usize {
        self.geometries.len()
    }

    /// Releases and returns the component geometries, leaving this collection empty.
    pub fn release_geometries(&mut self) -> Vec<Geometry> {
        let ret = std::mem::take(&mut self.geometries);
        self.geometry_changed_action();
        ret
    }

    /// Consumes this `GeometryCollection` and returns its component geometries.
    #[inline]
    pub fn into_geometries(self) -> Vec<Geometry> {
        self.geometries
    }

    /// Iterates over component [`Geometry`] references.
    #[inline]
    pub fn iter(&self) -> std::slice::Iter<'_, Geometry> {
        self.geometries.iter()
    }

    /// Returns the first non-empty component's first 2D coordinate, or `None` if empty.
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.geometries.iter().find_map(Geometry::coordinate)
    }

    /// Collects all coordinates of all component geometries into a [`CoordinateSequence`].
    pub fn coordinates(&self) -> CoordinateSequence {
        let mut seq =
            CoordinateSequence::with_zm_capacity(self.num_points(), self.has_z(), self.has_m());
        for g in &self.geometries {
            let child = g.coordinates();
            seq.append(&child);
        }
        seq
    }

    /// Returns the total number of vertices across all component geometries.
    pub fn num_points(&self) -> usize {
        self.geometries.iter().map(Geometry::num_points).sum()
    }

    /// Returns `true` if all component geometries are empty (or there are none).
    pub fn is_empty(&self) -> bool {
        self.geometries.iter().all(Geometry::is_empty)
    }

    /// Returns the maximum dimension of components in this collection, or [`Dimension::False`] if empty.
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        if self.flags.has_polygons {
            Dimension::A
        } else if self.flags.has_lines {
            Dimension::L
        } else if self.flags.has_points {
            Dimension::P
        } else {
            Dimension::False
        }
    }

    /// Returns `true` if any component has dimension `d`.
    #[inline]
    pub const fn has_dimension(&self, d: Dimension) -> bool {
        match d {
            Dimension::A => self.flags.has_polygons,
            Dimension::L => self.flags.has_lines,
            Dimension::P => self.flags.has_points,
            _ => false,
        }
    }

    /// Returns `true` if this collection is empty or consists strictly of components of dimension `d`,
    /// matching GEOS `GeometryCollection::isDimensionStrict`.
    pub fn is_dimension_strict(&self, d: Dimension) -> bool {
        if self.is_empty() {
            return true;
        }
        match d {
            Dimension::A => {
                self.flags.has_polygons && !self.flags.has_lines && !self.flags.has_points
            }
            Dimension::L => {
                !self.flags.has_polygons && self.flags.has_lines && !self.flags.has_points
            }
            Dimension::P => {
                !self.flags.has_polygons && !self.flags.has_lines && self.flags.has_points
            }
            _ => false,
        }
    }

    /// Returns the maximum boundary dimension of components in this collection.
    pub fn boundary_dimension(&self) -> Dimension {
        self.geometries
            .iter()
            .map(Geometry::boundary_dimension)
            .fold(Dimension::False, Ord::max)
    }

    /// Returns the maximum coordinate dimension (`2`, `3`, or `4`) across components (`2` if empty).
    pub fn coordinate_dimension(&self) -> u8 {
        self.geometries
            .iter()
            .map(Geometry::coordinate_dimension)
            .fold(2, u8::max)
    }

    /// Returns `true` if any component has Z ordinates.
    #[inline]
    pub const fn has_z(&self) -> bool {
        self.flags.has_z
    }

    /// Returns `true` if any component has M ordinates.
    #[inline]
    pub const fn has_m(&self) -> bool {
        self.flags.has_m
    }

    /// Returns `true` if any component contains curved segments.
    #[inline]
    pub const fn has_curved_components(&self) -> bool {
        self.flags.has_curves
    }

    /// Returns `true` if any component is a curved geometry type.
    #[inline]
    pub const fn has_curved_types(&self) -> bool {
        self.flags.has_curved_types
    }

    /// Returns `"GeometryCollection"`.
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        GEOMETRY_COLLECTION_TYPE_NAME
    }

    /// Returns [`GeometryTypeId::GeometryCollection`].
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        GeometryTypeId::GeometryCollection
    }

    /// Returns [`GeometrySortIndex::GeometryCollection`].
    #[inline]
    pub const fn sort_index(&self) -> GeometrySortIndex {
        GeometrySortIndex::GeometryCollection
    }

    /// Returns the cached bounding [`Envelope`] (null if empty).
    #[inline]
    pub const fn envelope_internal(&self) -> &Envelope {
        &self.envelope
    }

    /// Returns the bounding box as a [`Geometry`].
    pub fn envelope(&self) -> Geometry {
        self.factory().to_geometry(&self.envelope)
    }

    /// Returns [`GeosError::IllegalArgument`]: `getBoundary()` is not supported on `GeometryCollection`.
    pub fn boundary(&self) -> GeosResult<Geometry> {
        Err(GeosError::illegal_argument(
            "Operation not supported by GeometryCollection",
        ))
    }

    /// Returns the total 2D planar area of all component geometries.
    pub fn area(&self) -> f64 {
        self.geometries.iter().map(Geometry::area).sum()
    }

    /// Returns the total 2D planar length/perimeter of all component geometries.
    pub fn length(&self) -> f64 {
        self.geometries.iter().map(Geometry::length).sum()
    }

    /// Returns the SRID of this `GeometryCollection`.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.srid
    }

    /// Sets the SRID of this `GeometryCollection` and recursively of all component geometries.
    pub fn set_srid(&mut self, srid: i32) {
        self.srid = srid;
        for g in &mut self.geometries {
            g.set_srid(srid);
        }
    }

    /// Returns the [`PrecisionModel`] associated with this `GeometryCollection`.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.precision_model
    }

    /// Returns a [`GeometryFactory`] matching this collection's precision model and SRID.
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        GeometryFactory::with_precision_and_srid(self.precision_model, self.srid)
    }

    /// Returns a clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        let geoms = self
            .geometries
            .iter()
            .map(|g| g.with_factory(factory))
            .collect();
        Self::new(geoms, factory)
    }

    /// Normalizes each component geometry and sorts components in descending order
    /// (`a.compare_to(b) > 0`, matching GEOS `GeometryCollection::normalize()`).
    pub fn normalize(&mut self) {
        for g in &mut self.geometries {
            g.normalize();
        }
        self.geometries.sort_by(|a, b| b.cmp_geom(a));
    }

    /// Returns a new `GeometryCollection` with every component linearized according to `params`
    /// (`GeometryCollection::getLinearizedImpl`).
    pub fn linearized(&self, params: &CurveToLineParams) -> GeosResult<Self> {
        let mut lin_geoms = Vec::with_capacity(self.geometries.len());
        for g in &self.geometries {
            lin_geoms.push(g.linearized(params)?);
        }
        Ok(Self::new(lin_geoms, &self.factory()))
    }

    /// Returns a new `GeometryCollection` with every component reversed
    /// (preserving component order, matching `GeometryCollection::reverseImpl`).
    pub fn reverse(&self) -> Self {
        if self.is_empty() {
            return self.clone();
        }
        let reversed = self.geometries.iter().map(Geometry::reverse).collect();
        Self {
            geometries: reversed,
            flags: self.flags,
            envelope: self.envelope,
            precision_model: self.precision_model,
            srid: self.srid,
        }
    }

    /// Tests 2D structural equality within `tolerance` against another `GeometryCollection`.
    pub fn equals_exact(&self, other: &Self, tolerance: f64) -> bool {
        if self.geometries.len() != other.geometries.len() {
            return false;
        }
        self.geometries
            .iter()
            .zip(other.geometries.iter())
            .all(|(a, b)| a.equals_exact(b, tolerance))
    }

    /// Tests strict equality across all active dimensions (X, Y, Z, M, with `NaN == NaN`).
    pub fn equals_identical(&self, other: &Self) -> bool {
        if self.geometries.len() != other.geometries.len() {
            return false;
        }
        if self.envelope != other.envelope {
            return false;
        }
        self.geometries
            .iter()
            .zip(other.geometries.iter())
            .all(|(a, b)| a.equals_identical(b))
    }

    /// Compares this `GeometryCollection` to another (`-1`, `0`, or `1`).
    pub fn compare_to(&self, other: &Self) -> i32 {
        match self.cmp_geom(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares this `GeometryCollection` to another returning a total [`Ordering`].
    pub fn cmp_geom(&self, other: &Self) -> Ordering {
        if self.is_empty() && other.is_empty() {
            return Ordering::Equal;
        }
        if self.is_empty() {
            return Ordering::Less;
        }
        if other.is_empty() {
            return Ordering::Greater;
        }
        compare_slice(&self.geometries, &other.geometries, Geometry::cmp_geom)
    }

    /// Applies a read-only [`CoordinateFilter`] to all component geometries.
    pub fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        for g in &self.geometries {
            if filter.is_done() {
                break;
            }
            g.apply_ro(filter);
        }
    }

    /// Applies a read-write [`CoordinateMutator`] to all component geometries and refreshes cached state.
    pub fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        for g in &mut self.geometries {
            if filter.is_done() {
                break;
            }
            g.apply_rw(filter);
        }
        self.geometry_changed_action();
    }

    /// Visits all component geometries' [`CoordinateSequence`]s mutably and refreshes cached state.
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        for g in &mut self.geometries {
            g.visit_sequences_mut(f);
        }
        self.geometry_changed_action();
    }

    /// Applies a read-only [`CoordinateSequenceFilter`] to all component geometries.
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        for g in &self.geometries {
            g.apply_sequence_ro(filter);
            if filter.is_done() {
                break;
            }
        }
    }

    /// Applies a read-write [`CoordinateSequenceFilter`] to all component geometries.
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        for g in &mut self.geometries {
            g.apply_sequence_rw(filter);
            if filter.is_done() {
                break;
            }
        }
        if filter.is_geometry_changed() {
            self.geometry_changed();
        }
    }

    /// Recomputes cached state across this collection and all component geometries.
    pub fn geometry_changed(&mut self) {
        for g in &mut self.geometries {
            g.geometry_changed();
        }
        self.geometry_changed_action();
    }

    /// Recomputes this collection's cached envelope and flags from its components.
    pub fn geometry_changed_action(&mut self) {
        let (envelope, flags) = Self::compute_envelope_and_flags(&self.geometries);
        self.envelope = envelope;
        self.flags = flags;
    }
}

impl<'a> IntoIterator for &'a GeometryCollection {
    type Item = &'a Geometry;
    type IntoIter = std::slice::Iter<'a, Geometry>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl IntoIterator for GeometryCollection {
    type Item = Geometry;
    type IntoIter = std::vec::IntoIter<Geometry>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.geometries.into_iter()
    }
}

impl GeometryTypeName for GeometryCollection {
    const NAME: &'static str = GEOMETRY_COLLECTION_TYPE_NAME;
}

// ============================================================================
// Shared lexicographic slice comparator matching Geometry::compare(a, b)
// ============================================================================

pub(crate) fn compare_slice<T, F: Fn(&T, &T) -> Ordering>(a: &[T], b: &[T], cmp_fn: F) -> Ordering {
    for (x, y) in a.iter().zip(b.iter()) {
        match cmp_fn(x, y) {
            Ordering::Equal => {}
            ord => return ord,
        }
    }
    a.len().cmp(&b.len())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::FnCoordinateMutator;

    #[test]
    fn multipoint_semantics_srid_normalize_and_empty_element() {
        let gf = GeometryFactory::with_srid(3857);
        let p1 = gf.create_point_xy(CoordinateXY::new(1.0, 2.0));
        let p2 = gf.create_point_xy(CoordinateXY::new(5.0, 6.0));
        let mut mp = gf.create_multi_point(vec![p1, p2]);

        assert_eq!(mp.num_geometries(), 2);
        assert_eq!(mp.num_points(), 2);
        assert_eq!(mp.srid(), 3857);
        assert_eq!(mp.geometry_n(0).unwrap().srid(), 3857);
        assert_eq!(
            mp.envelope_internal(),
            &Envelope::from_xy(1.0, 5.0, 2.0, 6.0)
        );
        assert_eq!(mp.dimension(), Dimension::P);
        assert_eq!(mp.boundary_dimension(), Dimension::False);
        assert!(mp.boundary().is_empty());

        // SRID propagation
        mp.set_srid(4326);
        assert_eq!(mp.srid(), 4326);
        assert_eq!(mp.geometry_n(0).unwrap().srid(), 4326);
        assert_eq!(mp.geometry_n(1).unwrap().srid(), 4326);

        // normalize sorts descending
        mp.normalize();
        assert_eq!(mp.coordinate_n(0), Some(CoordinateXY::new(5.0, 6.0)));
        assert_eq!(mp.coordinate_n(1), Some(CoordinateXY::new(1.0, 2.0)));

        // reverse preserves order for MultiPoint
        let rev = mp.reverse();
        assert_eq!(rev.coordinate_n(0), Some(CoordinateXY::new(5.0, 6.0)));

        // MultiPoint([POINT EMPTY]) vs MultiPoint([])
        let mp_empty_el = gf.create_multi_point(vec![gf.create_empty_point(false, false)]);
        let mp_empty = gf.create_empty_multi_point();
        assert!(mp_empty_el.is_empty());
        assert_eq!(mp_empty_el.num_geometries(), 1);
        assert_eq!(mp_empty.num_geometries(), 0);
        assert_eq!(mp_empty.dimension(), Dimension::P);
        assert!(!mp_empty_el.equals_identical(&mp_empty));
        assert_eq!(mp_empty_el.compare_to(&mp_empty), 0);

        // Type validation on from_geometries
        let ls = gf.create_empty_line_string(false, false);
        assert!(gf
            .create_multi_point_from_geometries(vec![ls.into()])
            .is_err());
    }

    #[test]
    fn multilinestring_boundary_rules_and_closed() {
        let gf = GeometryFactory::new();

        let l1 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
            ]))
            .unwrap();
        let l2 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap();
        let mls = gf.create_multi_line_string(vec![l1, l2]);
        assert!(!mls.is_closed());
        assert_eq!(mls.length(), 2.0);
        assert_eq!(mls.boundary_dimension(), Dimension::P);

        // Under Mod-2: shared node (1,0) has valence 2 => not on boundary; boundary is {(0,0), (2,0)}
        let bdy = mls.boundary();
        let mp = bdy.as_multi_point().unwrap();
        assert_eq!(mp.num_geometries(), 2);
        assert_eq!(mp.coordinate_n(0), Some(CoordinateXY::new(0.0, 0.0)));
        assert_eq!(mp.coordinate_n(1), Some(CoordinateXY::new(2.0, 0.0)));

        // Under ENDPOINT rule: all 3 endpoints are on boundary
        let bdy_ep = mls.boundary_with_rule(BoundaryNodeRule::EndPoint);
        assert_eq!(bdy_ep.as_multi_point().unwrap().num_geometries(), 3);

        // Single boundary point returns Point (not MultiPoint)
        // Loop + tail meeting at (1, 0): (1, 0) has valence 3 (odd), (2, 0) has valence 1...
        // Actually 3 lines meeting at (0,0) with closed pair: let's build a Y with closed loop:
        // l_loop: (0,0)-(1,1)-(0,0) => (0,0) valence 2; l_tail: (0,0)-(5,0) => (0,0) valence 3, (5,0) valence 1 => 2 pts.
        // For valence 1 single boundary point: a line (0,0)-(1,0) + another (1,0)-(1,0) gives (0,0) val 1, (1,0) val 3.
        //Wait: 3 endpoints total is impossible (sum of degrees is always even = 2 * num_lines).
        // Under MONOVALENT_ENDPOINT rule: valence 3 is NOT in boundary, only valence 1 IS!
        let t1 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
            ]))
            .unwrap();
        let t2 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 1.0),
                CoordinateXY::new(1.0, 0.0),
            ]))
            .unwrap();
        let lollipop = gf.create_multi_line_string(vec![t1, t2]);
        // (0,0) has valence 1, (1,0) has valence 3 => MONOVALENT returns single Point(0,0)!
        let bdy_mono = lollipop.boundary_with_rule(BoundaryNodeRule::MonoValentEndPoint);
        assert_eq!(bdy_mono.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(bdy_mono.coordinate(), Some(CoordinateXY::new(0.0, 0.0)));

        // Closed MultiLineString from LinearRing via from_geometries
        let ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let closed_mls = gf
            .create_multi_line_string_from_geometries(vec![ring.into()])
            .unwrap();
        assert!(closed_mls.is_closed());
        assert_eq!(closed_mls.boundary_dimension(), Dimension::False);
        assert!(closed_mls.boundary().is_empty());

        // Empty MultiLineString is NOT closed and has boundary_dimension P
        let empty_mls = gf.create_empty_multi_line_string();
        assert!(!empty_mls.is_closed());
        assert_eq!(empty_mls.boundary_dimension(), Dimension::P);
    }

    #[test]
    fn multipolygon_and_geometry_collection_flags_and_operations() {
        let gf = GeometryFactory::new();
        let p1 = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let p2 = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(13.0, 0.0),
                CoordinateXY::new(13.0, 3.0),
                CoordinateXY::new(10.0, 3.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap();
        let mut mp = gf.create_multi_polygon(vec![p1.clone(), p2.clone()]);
        assert_eq!(mp.area(), 13.0);
        assert_eq!(mp.length(), 20.0);
        assert_eq!(
            mp.envelope_internal(),
            &Envelope::from_xy(0.0, 13.0, 0.0, 3.0)
        );
        let mp_bdy = mp.boundary();
        assert_eq!(mp_bdy.geometry_type_id(), GeometryTypeId::MultiLineString);
        assert_eq!(mp_bdy.num_geometries(), 2);

        // normalize sorts polygons descending (p2 before p1)
        mp.normalize();
        assert_eq!(mp.geometry_n(0).unwrap().area(), 9.0);
        assert_eq!(mp.geometry_n(1).unwrap().area(), 4.0);

        // GeometryCollection flags, dimension, strictness, mixed-dimension, boundary error
        let empty_gc = gf.create_empty_geometry_collection();
        assert!(empty_gc.is_empty());
        assert_eq!(empty_gc.dimension(), Dimension::False);
        assert!(empty_gc.is_dimension_strict(Dimension::P));
        assert!(empty_gc.is_dimension_strict(Dimension::L));
        assert!(empty_gc.is_dimension_strict(Dimension::A));
        assert!(empty_gc.boundary().is_err());

        let pt = gf.create_point_xy(CoordinateXY::new(1.0, 1.0));
        let mut mixed_gc = gf.create_geometry_collection(vec![pt.into(), p1.into()]);
        assert_eq!(mixed_gc.dimension(), Dimension::A);
        assert!(mixed_gc.has_dimension(Dimension::P));
        assert!(!mixed_gc.has_dimension(Dimension::L));
        assert!(mixed_gc.has_dimension(Dimension::A));
        assert!(!mixed_gc.is_dimension_strict(Dimension::A));
        assert!(Geometry::GeometryCollection(mixed_gc.clone()).is_mixed_dimension());
        assert!(mixed_gc.boundary().is_err());

        // normalize puts Polygon (sort_index 5) before Point (sort_index 0) because descending!
        mixed_gc.normalize();
        assert_eq!(
            mixed_gc.geometry_n(0).unwrap().geometry_type_id(),
            GeometryTypeId::Polygon
        );
        assert_eq!(
            mixed_gc.geometry_n(1).unwrap().geometry_type_id(),
            GeometryTypeId::Point
        );

        // apply_rw updates collection envelope
        let mut shift = FnCoordinateMutator(|c: &mut CoordinateXY| c.x += 100.0);
        mixed_gc.apply_rw(&mut shift);
        assert_eq!(
            mixed_gc.envelope_internal(),
            &Envelope::from_xy(100.0, 102.0, 0.0, 2.0)
        );

        // release_geometries resets collection to empty with null envelope and False dimension
        let released = mixed_gc.release_geometries();
        assert_eq!(released.len(), 2);
        assert!(mixed_gc.is_empty());
        assert!(mixed_gc.envelope_internal().is_null());
        assert_eq!(mixed_gc.dimension(), Dimension::False);
    }
}

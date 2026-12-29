//! Geometry combining and mapping utilities matching GEOS 3.15.1:
//! - [`GeometryCombiner`] (`GeometryCombiner.h/.cpp`)
//! - [`GeometryMapper`] (`GeometryMapper.h/.cpp`)

use crate::core::GeosResult;

use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{Geometry, GeometryRef};

// ============================================================================
// GeometryCombiner
// ============================================================================

/// Combines multiple [`Geometry`] objects into a single [`Geometry`] or collection
/// of the most appropriate type (`geos::geom::util::GeometryCombiner`).
///
/// Input geometries that are already collections have their immediate elements
/// extracted (one level deep) before building the output geometry.
#[derive(Debug, Clone)]
pub struct GeometryCombiner {
    input_geoms: Vec<Geometry>,
    skip_empty: bool,
}

impl GeometryCombiner {
    /// Creates a new `GeometryCombiner` taking ownership of `geoms` and unpacking
    /// immediate elements of any collection inputs.
    pub fn new(geoms: Vec<Geometry>) -> Self {
        let mut input_geoms = Vec::with_capacity(geoms.len());
        for geom in geoms {
            Self::push_unpacked(geom, &mut input_geoms);
        }
        Self {
            input_geoms,
            skip_empty: false,
        }
    }

    /// Creates a new `GeometryCombiner` by cloning immediate elements from `geoms`.
    pub fn from_refs(geoms: &[GeometryRef<'_>]) -> Self {
        let mut input_geoms = Vec::with_capacity(geoms.len());
        for &geom in geoms {
            for i in 0..geom.num_geometries() {
                if let Some(part) = geom.geometry_n(i) {
                    input_geoms.push(part.to_owned_geometry());
                }
            }
        }
        Self {
            input_geoms,
            skip_empty: false,
        }
    }

    /// Creates a new `GeometryCombiner` from a slice of `&Geometry` references.
    pub fn from_slice(geoms: &[&Geometry]) -> Self {
        let refs: Vec<GeometryRef<'_>> = geoms.iter().map(|g| g.as_ref()).collect();
        Self::from_refs(&refs)
    }

    fn push_unpacked(geom: Geometry, out: &mut Vec<Geometry>) {
        match geom {
            Geometry::MultiPoint(mp) => {
                for pt in mp.into_geometries() {
                    out.push(Geometry::Point(pt));
                }
            }
            Geometry::MultiLineString(mls) => {
                for ls in mls.into_geometries() {
                    out.push(Geometry::LineString(ls));
                }
            }
            Geometry::MultiPolygon(mp) => {
                for poly in mp.into_geometries() {
                    out.push(Geometry::Polygon(poly));
                }
            }
            Geometry::MultiCurve(mc) => {
                for curve in mc.into_geometries() {
                    out.push(curve.into());
                }
            }
            Geometry::MultiSurface(ms) => {
                for surface in ms.into_geometries() {
                    out.push(surface.into());
                }
            }
            Geometry::GeometryCollection(gc) => {
                for sub in gc.into_geometries() {
                    out.push(sub);
                }
            }
            atomic => out.push(atomic),
        }
    }

    /// Configures whether empty elements are omitted when combining.
    #[inline]
    pub fn set_skip_empty(&mut self, skip_empty: bool) {
        self.skip_empty = skip_empty;
    }

    /// Builder-style setter for `skip_empty`.
    #[inline]
    pub fn with_skip_empty(mut self, skip_empty: bool) -> Self {
        self.skip_empty = skip_empty;
        self
    }

    /// Extracts the [`GeometryFactory`] of the first input geometry, or the default
    /// factory if no input geometries are present.
    #[inline]
    pub fn extract_factory(&self) -> GeometryFactory {
        self.input_geoms
            .first()
            .map_or_else(GeometryFactory::new, Geometry::factory)
    }

    /// Combines the inputs into the simplest possible [`Geometry`].
    pub fn combine(mut self) -> GeosResult<Geometry> {
        let geom_factory = self.extract_factory();

        if self.skip_empty {
            self.input_geoms.retain(|g| !g.is_empty());
        }

        geom_factory.build_geometry(self.input_geoms)
    }

    /// Combines an owned vector of geometries.
    #[inline]
    pub fn combine_all(geoms: Vec<Geometry>) -> GeosResult<Geometry> {
        Self::new(geoms).combine()
    }

    /// Copies and combines a slice of borrowed geometries.
    #[inline]
    pub fn combine_refs(geoms: &[GeometryRef<'_>]) -> GeosResult<Geometry> {
        Self::from_refs(geoms).combine()
    }

    /// Combines two owned geometries.
    #[inline]
    pub fn combine2(g0: Geometry, g1: Geometry) -> GeosResult<Geometry> {
        Self::new(vec![g0, g1]).combine()
    }

    /// Copies and combines two borrowed geometries.
    #[inline]
    pub fn combine2_ref(g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        Self::from_refs(&[g0.as_ref(), g1.as_ref()]).combine()
    }

    /// Combines three owned geometries.
    #[inline]
    pub fn combine3(g0: Geometry, g1: Geometry, g2: Geometry) -> GeosResult<Geometry> {
        Self::new(vec![g0, g1, g2]).combine()
    }

    /// Copies and combines three borrowed geometries.
    #[inline]
    pub fn combine3_ref(g0: &Geometry, g1: &Geometry, g2: &Geometry) -> GeosResult<Geometry> {
        Self::from_refs(&[g0.as_ref(), g1.as_ref(), g2.as_ref()]).combine()
    }
}

// ============================================================================
// GeometryMapper
// ============================================================================

/// Methods to map members or atomic elements of a [`Geometry`] through user-provided
/// operations (`geos::geom::util::GeometryMapper`).
pub struct GeometryMapper;

impl GeometryMapper {
    /// Maps the first-level members of `geom` using `op`, skipping `None` results,
    /// and builds a geometry of the most specific type.
    pub fn map<F>(geom: &Geometry, mut op: F) -> GeosResult<Geometry>
    where
        F: FnMut(GeometryRef<'_>) -> Option<Geometry>,
    {
        Self::try_map(geom, |g| Ok(op(g)))
    }

    /// Fallible variant of [`Self::map`].
    pub fn try_map<F>(geom: &Geometry, mut op: F) -> GeosResult<Geometry>
    where
        F: FnMut(GeometryRef<'_>) -> GeosResult<Option<Geometry>>,
    {
        let mut mapped = Vec::with_capacity(geom.num_geometries());
        for i in 0..geom.num_geometries() {
            if let Some(subgeom) = geom.geometry_n(i) {
                if let Some(g) = op(subgeom)? {
                    mapped.push(g);
                }
            }
        }
        geom.factory().build_geometry(mapped)
    }

    /// Maps all atomic elements of `geom` (recursively flattening collections)
    /// via `op`, discarding `None` and empty results, and flattening any
    /// collections returned by `op` into an atomic geometry or flat collection.
    ///
    /// If no non-empty results remain, returns an empty geometry of dimension
    /// `empty_dim` (`-1` = `GeometryCollection`, `0` = `Point`, `1` = `LineString`,
    /// `2` = `Polygon`).
    pub fn flat_map<F>(geom: &Geometry, empty_dim: i32, mut op: F) -> GeosResult<Geometry>
    where
        F: FnMut(GeometryRef<'_>) -> Option<Geometry>,
    {
        Self::try_flat_map(geom, empty_dim, |g| Ok(op(g)))
    }

    /// Fallible variant of [`Self::flat_map`].
    pub fn try_flat_map<F>(geom: &Geometry, empty_dim: i32, mut op: F) -> GeosResult<Geometry>
    where
        F: FnMut(GeometryRef<'_>) -> GeosResult<Option<Geometry>>,
    {
        let mut mapped = Vec::new();
        Self::flat_map_rec(geom.as_ref(), &mut op, &mut mapped)?;

        if mapped.is_empty() {
            return geom.factory().create_empty_by_dimension(empty_dim);
        }
        if mapped.len() == 1 {
            return Ok(mapped.pop().expect("len == 1"));
        }
        geom.factory().build_geometry(mapped)
    }

    fn flat_map_rec<F>(
        geom: GeometryRef<'_>,
        op: &mut F,
        mapped: &mut Vec<Geometry>,
    ) -> GeosResult<()>
    where
        F: FnMut(GeometryRef<'_>) -> GeosResult<Option<Geometry>>,
    {
        for i in 0..geom.num_geometries() {
            let Some(g) = geom.geometry_n(i) else {
                continue;
            };
            if g.is_collection() {
                Self::flat_map_rec(g, op, mapped)?;
            } else if let Some(res) = op(g)? {
                if !res.is_empty() {
                    Self::add_flat(res, mapped);
                }
            }
        }
        Ok(())
    }

    fn add_flat(geom: Geometry, geom_list: &mut Vec<Geometry>) {
        if geom.is_empty() {
            return;
        }
        match geom {
            Geometry::MultiPoint(mp) => {
                for pt in mp.into_geometries() {
                    Self::add_flat(Geometry::Point(pt), geom_list);
                }
            }
            Geometry::MultiLineString(mls) => {
                for ls in mls.into_geometries() {
                    Self::add_flat(Geometry::LineString(ls), geom_list);
                }
            }
            Geometry::MultiPolygon(mp) => {
                for poly in mp.into_geometries() {
                    Self::add_flat(Geometry::Polygon(poly), geom_list);
                }
            }
            Geometry::MultiCurve(mc) => {
                for curve in mc.into_geometries() {
                    Self::add_flat(curve.into(), geom_list);
                }
            }
            Geometry::MultiSurface(ms) => {
                for surface in ms.into_geometries() {
                    Self::add_flat(surface.into(), geom_list);
                }
            }
            Geometry::GeometryCollection(gc) => {
                for sub in gc.into_geometries() {
                    Self::add_flat(sub, geom_list);
                }
            }
            atomic => geom_list.push(atomic),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::geometry::GeometryTypeId;

    #[test]
    fn combiner_unpacks_one_level_and_supports_skip_empty() {
        let gf = GeometryFactory::with_srid(4326);
        let p1: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let p2: Geometry = gf.create_point_xy(CoordinateXY::new(3.0, 4.0)).into();
        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(5.0, 6.0)),
                gf.create_point_xy(CoordinateXY::new(7.0, 8.0)),
            ])
            .into();

        // Combining Point + MultiPoint produces flat MultiPoint of 3 points
        let combined = GeometryCombiner::combine2_ref(&p1, &mp).unwrap();
        assert_eq!(combined.geometry_type_id(), GeometryTypeId::MultiPoint);
        assert_eq!(combined.num_geometries(), 3);
        assert_eq!(combined.srid(), 4326);

        // Combining Point + LineString produces GeometryCollection
        let ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
            ]))
            .unwrap()
            .into();
        let mixed = GeometryCombiner::combine3(p1.clone(), p2, ls).unwrap();
        assert_eq!(mixed.geometry_type_id(), GeometryTypeId::GeometryCollection);
        assert_eq!(mixed.num_geometries(), 3);

        // skip_empty omits empty atomic geometries while preserving factory SRID
        let empty_pt: Geometry = gf.create_empty_point(false, false).into();
        let kept_empty = GeometryCombiner::new(vec![empty_pt.clone(), p1.clone()])
            .combine()
            .unwrap();
        assert_eq!(kept_empty.geometry_type_id(), GeometryTypeId::MultiPoint);
        assert_eq!(kept_empty.num_geometries(), 2);

        let skipped_empty = GeometryCombiner::new(vec![empty_pt.clone(), p1])
            .with_skip_empty(true)
            .combine()
            .unwrap();
        assert_eq!(skipped_empty.geometry_type_id(), GeometryTypeId::Point);

        let all_empty_skipped = GeometryCombiner::new(vec![empty_pt])
            .with_skip_empty(true)
            .combine()
            .unwrap();
        assert!(all_empty_skipped.is_empty());
        assert_eq!(all_empty_skipped.srid(), 4326);
    }

    #[test]
    fn mapper_map_and_flat_map_semantics() {
        let gf = GeometryFactory::new();
        let p1 = gf.create_point_xy(CoordinateXY::new(1.0, 1.0));
        let p2 = gf.create_point_xy(CoordinateXY::new(2.0, 2.0));
        let mp: Geometry = gf.create_multi_point(vec![p1.clone(), p2.clone()]).into();
        let gc: Geometry = gf
            .create_geometry_collection(vec![mp.clone(), p1.clone().into()])
            .into();

        // map only visits first level; returning None skips element
        let mapped = GeometryMapper::map(&mp, |g| {
            let c = g.coordinate()?;
            if c.x == 1.0 {
                None
            } else {
                Some(
                    gf.create_point_xy(CoordinateXY::new(c.x * 10.0, c.y * 10.0))
                        .into(),
                )
            }
        })
        .unwrap();
        assert_eq!(mapped.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(mapped.coordinate(), Some(CoordinateXY::new(20.0, 20.0)));

        // flat_map flattens nested collections both on input and output
        let flat = GeometryMapper::flat_map(&gc, 0, |g| {
            let c = g.coordinate()?;
            Some(
                gf.create_multi_point(vec![
                    gf.create_point_xy(c),
                    gf.create_point_xy(CoordinateXY::new(c.x + 100.0, c.y)),
                ])
                .into(),
            )
        })
        .unwrap();
        assert_eq!(flat.geometry_type_id(), GeometryTypeId::MultiPoint);
        assert_eq!(flat.num_geometries(), 6);

        // flat_map returning all empty yields empty geometry of requested empty_dim
        let empty_line = GeometryMapper::flat_map(&gc, 1, |_| None).unwrap();
        assert_eq!(empty_line.geometry_type_id(), GeometryTypeId::LineString);
        assert!(empty_line.is_empty());
    }
}

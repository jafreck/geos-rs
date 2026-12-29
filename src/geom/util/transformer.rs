//! Extensible geometry transformation framework (`geos::geom::util::GeometryTransformer`)
//! matching GEOS 3.15.1 (`include/geos/geom/util/GeometryTransformer.h` and
//! `src/geom/util/GeometryTransformer.cpp`).

use crate::core::{CoordinateSequence, GeosResult};

use crate::geom::circular_string::CircularString;
use crate::geom::collection::{GeometryCollection, MultiLineString, MultiPoint, MultiPolygon};
use crate::geom::compound_curve::CompoundCurve;
use crate::geom::curve::{Curve, SimpleCurve};
use crate::geom::curve_polygon::CurvePolygon;
use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{Geometry, GeometryRef};
use crate::geom::line_string::LineString;
use crate::geom::linear_ring::LinearRing;
use crate::geom::multi_curve::MultiCurve;
use crate::geom::multi_surface::MultiSurface;
use crate::geom::point::Point;
use crate::geom::polygon::Polygon;

/// Behavioral flags controlling [`GeometryTransformer`] structural conversions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TransformerOptions {
    /// If `true`, empty sub-geometries are omitted from transformed `GeometryCollection`s
    /// (default: `true`).
    pub prune_empty_geometry: bool,
    /// If `true`, a transformed `GeometryCollection` remains a general `GeometryCollection`
    /// even if its transformed elements are homogeneous (default: `true`).
    pub preserve_geometry_collection_type: bool,
    /// If `true`, `transform_linear_ring` preserves `LinearRing` even for sequences with
    /// fewer than 4 points instead of downgrading to `LineString` (default: `false`).
    pub preserve_type: bool,
    /// If `true`, polygon interior rings that transform into non-`LinearRing` geometries
    /// are skipped rather than downgrading the parent polygon (default: `false`).
    pub skip_transformed_invalid_interior_rings: bool,
}

impl Default for TransformerOptions {
    #[inline]
    fn default() -> Self {
        Self {
            prune_empty_geometry: true,
            preserve_geometry_collection_type: true,
            preserve_type: false,
            skip_transformed_invalid_interior_rings: false,
        }
    }
}

/// Framework trait for recursively transforming a [`Geometry`] into a new [`Geometry`],
/// possibly changing component types while maintaining valid parent structure
/// (`geos::geom::util::GeometryTransformer`).
///
/// Implementors override whichever `transform_*` methods they need and may delegate to
/// the `default_transform_*` free functions in this module (equivalent to calling
/// `GeometryTransformer::transformX(...)` in C++).
pub trait GeometryTransformer {
    /// Returns the configuration flags for this transformer.
    #[inline]
    fn options(&self) -> TransformerOptions {
        TransformerOptions::default()
    }

    /// Transforms a coordinate sequence belonging to `parent`.
    ///
    /// Default implementation clones `coords`.
    fn transform_coordinates(
        &mut self,
        coords: &CoordinateSequence,
        _parent: GeometryRef<'_>,
    ) -> GeosResult<CoordinateSequence> {
        Ok(coords.clone())
    }

    /// Transforms a [`Point`].
    fn transform_point(
        &mut self,
        geom: &Point,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        default_transform_point(self, geom, parent, factory)
    }

    /// Transforms a [`MultiPoint`].
    fn transform_multi_point(
        &mut self,
        geom: &MultiPoint,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        default_transform_multi_point(self, geom, parent, factory)
    }

    /// Transforms a [`LinearRing`].
    fn transform_linear_ring(
        &mut self,
        geom: &LinearRing,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        default_transform_linear_ring(self, geom, parent, factory)
    }

    /// Transforms a [`LineString`].
    fn transform_line_string(
        &mut self,
        geom: &LineString,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        default_transform_line_string(self, geom, parent, factory)
    }

    /// Transforms a [`CircularString`].
    fn transform_circular_string(
        &mut self,
        geom: &CircularString,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        default_transform_circular_string(self, geom, parent, factory)
    }

    /// Transforms a [`CompoundCurve`].
    fn transform_compound_curve(
        &mut self,
        geom: &CompoundCurve,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        default_transform_compound_curve(self, geom, parent, factory)
    }

    /// Transforms a [`MultiLineString`].
    fn transform_multi_line_string(
        &mut self,
        geom: &MultiLineString,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        default_transform_multi_line_string(self, geom, parent, factory)
    }

    /// Transforms a [`MultiCurve`].
    fn transform_multi_curve(
        &mut self,
        geom: &MultiCurve,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        default_transform_multi_curve(self, geom, parent, factory)
    }

    /// Transforms a [`Polygon`].
    fn transform_polygon(
        &mut self,
        geom: &Polygon,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        default_transform_polygon(self, geom, parent, factory)
    }

    /// Transforms a [`CurvePolygon`].
    fn transform_curve_polygon(
        &mut self,
        geom: &CurvePolygon,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        default_transform_curve_polygon(self, geom, parent, factory)
    }

    /// Transforms a [`MultiPolygon`].
    fn transform_multi_polygon(
        &mut self,
        geom: &MultiPolygon,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        default_transform_multi_polygon(self, geom, parent, factory)
    }

    /// Transforms a [`MultiSurface`].
    fn transform_multi_surface(
        &mut self,
        geom: &MultiSurface,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        default_transform_multi_surface(self, geom, parent, factory)
    }

    /// Transforms a [`GeometryCollection`].
    fn transform_geometry_collection(
        &mut self,
        geom: &GeometryCollection,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        default_transform_geometry_collection(self, geom, parent, factory)
    }

    /// Transforms `input_geom`, always returning a [`Geometry`].
    ///
    /// Empty input geometries are cloned directly to preserve type and Z/M dimensionality.
    fn transform(&mut self, input_geom: &Geometry) -> GeosResult<Geometry> {
        self.transform_ref(input_geom.as_ref())
    }

    /// Transforms a borrowed [`GeometryRef`], always returning a [`Geometry`].
    fn transform_ref(&mut self, input_geom: GeometryRef<'_>) -> GeosResult<Geometry> {
        let factory = input_geom.factory();
        match self.transform_ref_opt(input_geom, &factory)? {
            Some(g) => Ok(g),
            None => factory.create_empty_geometry(
                input_geom.geometry_type_id(),
                input_geom.has_z(),
                input_geom.has_m(),
            ),
        }
    }

    /// Transforms `input_geom` using `factory`, preserving `None` if an overridden
    /// `transform_*` method returns `Ok(None)`.
    fn transform_ref_opt(
        &mut self,
        input_geom: GeometryRef<'_>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        if input_geom.is_empty() {
            return Ok(Some(input_geom.to_owned_geometry()));
        }

        match input_geom {
            GeometryRef::Point(g) => self.transform_point(g, None, factory),
            GeometryRef::LineString(g) => self.transform_line_string(g, None, factory),
            GeometryRef::LinearRing(g) => self.transform_linear_ring(g, None, factory),
            GeometryRef::Polygon(g) => self.transform_polygon(g, None, factory),
            GeometryRef::CircularString(g) => self.transform_circular_string(g, None, factory),
            GeometryRef::CompoundCurve(g) => self.transform_compound_curve(g, None, factory),
            GeometryRef::CurvePolygon(g) => self.transform_curve_polygon(g, None, factory),
            GeometryRef::MultiPoint(g) => self.transform_multi_point(g, None, factory),
            GeometryRef::MultiLineString(g) => self.transform_multi_line_string(g, None, factory),
            GeometryRef::MultiPolygon(g) => self.transform_multi_polygon(g, None, factory),
            GeometryRef::MultiCurve(g) => self.transform_multi_curve(g, None, factory),
            GeometryRef::MultiSurface(g) => self.transform_multi_surface(g, None, factory),
            GeometryRef::GeometryCollection(g) => {
                self.transform_geometry_collection(g, None, factory)
            }
        }
    }
}

/// Default `Point` transformation (`GeometryTransformer::transformPoint`).
pub fn default_transform_point<T: GeometryTransformer + ?Sized>(
    transformer: &mut T,
    geom: &Point,
    _parent: Option<GeometryRef<'_>>,
    factory: &GeometryFactory,
) -> GeosResult<Option<Geometry>> {
    let cs = transformer.transform_coordinates(geom.coordinates_ro(), GeometryRef::Point(geom))?;
    Ok(Some(Geometry::Point(
        factory.create_point_from_sequence(cs)?,
    )))
}

/// Default `MultiPoint` transformation (`GeometryTransformer::transformMultiPoint`).
pub fn default_transform_multi_point<T: GeometryTransformer + ?Sized>(
    transformer: &mut T,
    geom: &MultiPoint,
    _parent: Option<GeometryRef<'_>>,
    factory: &GeometryFactory,
) -> GeosResult<Option<Geometry>> {
    let mut trans_geom_list = Vec::with_capacity(geom.num_geometries());
    let parent_ref = Some(GeometryRef::MultiPoint(geom));

    for p in geom.geometries() {
        let Some(transform_geom) = transformer.transform_point(p, parent_ref, factory)? else {
            continue;
        };
        if transform_geom.is_empty() {
            continue;
        }
        trans_geom_list.push(transform_geom);
    }

    if trans_geom_list.is_empty() {
        return Ok(Some(Geometry::MultiPoint(
            factory.create_empty_multi_point(),
        )));
    }
    Ok(Some(factory.build_geometry(trans_geom_list)?))
}

/// Default `LinearRing` transformation (`GeometryTransformer::transformLinearRing`).
pub fn default_transform_linear_ring<T: GeometryTransformer + ?Sized>(
    transformer: &mut T,
    geom: &LinearRing,
    _parent: Option<GeometryRef<'_>>,
    factory: &GeometryFactory,
) -> GeosResult<Option<Geometry>> {
    let seq =
        transformer.transform_coordinates(geom.coordinates_ro(), GeometryRef::LinearRing(geom))?;
    let seq_size = seq.len();

    if seq_size > 0 && seq_size < 4 && !transformer.options().preserve_type {
        Ok(Some(Geometry::LineString(factory.create_line_string(seq)?)))
    } else {
        Ok(Some(Geometry::LinearRing(factory.create_linear_ring(seq)?)))
    }
}

/// Default `LineString` transformation (`GeometryTransformer::transformLineString`).
pub fn default_transform_line_string<T: GeometryTransformer + ?Sized>(
    transformer: &mut T,
    geom: &LineString,
    _parent: Option<GeometryRef<'_>>,
    factory: &GeometryFactory,
) -> GeosResult<Option<Geometry>> {
    let seq =
        transformer.transform_coordinates(geom.coordinates_ro(), GeometryRef::LineString(geom))?;
    Ok(Some(Geometry::LineString(factory.create_line_string(seq)?)))
}

/// Default `CircularString` transformation (`GeometryTransformer::transformCircularString`).
pub fn default_transform_circular_string<T: GeometryTransformer + ?Sized>(
    transformer: &mut T,
    geom: &CircularString,
    _parent: Option<GeometryRef<'_>>,
    factory: &GeometryFactory,
) -> GeosResult<Option<Geometry>> {
    let seq = transformer
        .transform_coordinates(geom.coordinates_ro(), GeometryRef::CircularString(geom))?;
    Ok(Some(Geometry::CircularString(
        factory.create_circular_string(seq)?,
    )))
}

/// Default `CompoundCurve` transformation (`GeometryTransformer::transformCompoundCurve`).
pub fn default_transform_compound_curve<T: GeometryTransformer + ?Sized>(
    transformer: &mut T,
    geom: &CompoundCurve,
    _parent: Option<GeometryRef<'_>>,
    factory: &GeometryFactory,
) -> GeosResult<Option<Geometry>> {
    let parent_ref = Some(GeometryRef::CompoundCurve(geom));
    let mut curves: Vec<SimpleCurve> = Vec::with_capacity(geom.num_curves());
    let mut components: Vec<Geometry> = Vec::new();
    let mut output_is_compound_curve = true;

    for curve in geom.curves() {
        let transformed = match curve {
            SimpleCurve::CircularString(cs) => {
                transformer.transform_circular_string(cs, parent_ref, factory)?
            }
            SimpleCurve::LineString(ls) => {
                transformer.transform_line_string(ls, parent_ref, factory)?
            }
            SimpleCurve::LinearRing(lr) => {
                transformer.transform_line_string(lr.as_line_string(), parent_ref, factory)?
            }
        };

        let Some(transform_geom) = transformed else {
            continue;
        };
        if transform_geom.is_empty() {
            continue;
        }

        if output_is_compound_curve {
            match transform_geom {
                Geometry::LineString(g) => curves.push(SimpleCurve::LineString(g)),
                Geometry::LinearRing(g) => curves.push(SimpleCurve::LinearRing(g)),
                Geometry::CircularString(g) => curves.push(SimpleCurve::CircularString(g)),
                other => {
                    output_is_compound_curve = false;
                    for c in curves.drain(..) {
                        components.push(Curve::from(c).into());
                    }
                    components.push(other);
                }
            }
        } else {
            components.push(transform_geom);
        }
    }

    if output_is_compound_curve {
        Ok(Some(Geometry::CompoundCurve(
            factory.create_compound_curve(curves)?,
        )))
    } else {
        Ok(Some(factory.build_geometry(components)?))
    }
}

/// Default `MultiLineString` transformation (`GeometryTransformer::transformMultiLineString`).
pub fn default_transform_multi_line_string<T: GeometryTransformer + ?Sized>(
    transformer: &mut T,
    geom: &MultiLineString,
    _parent: Option<GeometryRef<'_>>,
    factory: &GeometryFactory,
) -> GeosResult<Option<Geometry>> {
    let mut trans_geom_list = Vec::with_capacity(geom.num_geometries());
    let parent_ref = Some(GeometryRef::MultiLineString(geom));

    for l in geom.geometries() {
        let Some(transform_geom) = transformer.transform_line_string(l, parent_ref, factory)?
        else {
            continue;
        };
        if transform_geom.is_empty() {
            continue;
        }
        trans_geom_list.push(transform_geom);
    }

    if trans_geom_list.is_empty() {
        return Ok(Some(Geometry::MultiLineString(
            factory.create_empty_multi_line_string(),
        )));
    }
    Ok(Some(factory.build_geometry(trans_geom_list)?))
}

/// Default `MultiCurve` transformation (`GeometryTransformer::transformMultiCurve`).
pub fn default_transform_multi_curve<T: GeometryTransformer + ?Sized>(
    transformer: &mut T,
    geom: &MultiCurve,
    _parent: Option<GeometryRef<'_>>,
    factory: &GeometryFactory,
) -> GeosResult<Option<Geometry>> {
    let mut components = Vec::with_capacity(geom.num_geometries());
    for curve in geom.geometries() {
        let Some(transform_geom) =
            transformer.transform_ref_opt(curve.as_ref().as_geometry_ref(), factory)?
        else {
            continue;
        };
        if transform_geom.is_empty() {
            continue;
        }
        components.push(transform_geom);
    }

    if components.is_empty() {
        return Ok(Some(Geometry::MultiCurve(
            factory.create_empty_multi_curve(),
        )));
    }
    Ok(Some(factory.build_geometry(components)?))
}

/// Default `Polygon` transformation (`GeometryTransformer::transformPolygon`).
pub fn default_transform_polygon<T: GeometryTransformer + ?Sized>(
    transformer: &mut T,
    geom: &Polygon,
    _parent: Option<GeometryRef<'_>>,
    factory: &GeometryFactory,
) -> GeosResult<Option<Geometry>> {
    let parent_ref = Some(GeometryRef::Polygon(geom));
    let opts = transformer.options();

    let shell = transformer.transform_linear_ring(geom.exterior_ring(), parent_ref, factory)?;
    let mut is_all_valid_linear_rings =
        matches!(&shell, Some(Geometry::LinearRing(r)) if !r.is_empty());

    let mut holes = Vec::with_capacity(geom.num_interior_rings());
    for hole_in in geom.interior_rings() {
        let Some(hole) = transformer.transform_linear_ring(hole_in, parent_ref, factory)? else {
            continue;
        };
        if hole.is_empty() {
            continue;
        }
        match hole {
            Geometry::LinearRing(lr) => holes.push(lr),
            _ => {
                if opts.skip_transformed_invalid_interior_rings {
                    continue;
                }
                is_all_valid_linear_rings = false;
            }
        }
    }

    if is_all_valid_linear_rings {
        if let Some(Geometry::LinearRing(shell_lr)) = shell {
            return Ok(Some(Geometry::Polygon(
                factory.create_polygon(shell_lr, holes)?,
            )));
        }
    }

    let mut components = Vec::with_capacity(holes.len() + 1);
    if let Some(s) = shell {
        components.push(s);
    }
    for h in holes {
        components.push(Geometry::LinearRing(h));
    }
    Ok(Some(factory.build_geometry(components)?))
}

/// Default `MultiPolygon` transformation (`GeometryTransformer::transformMultiPolygon`).
pub fn default_transform_multi_polygon<T: GeometryTransformer + ?Sized>(
    transformer: &mut T,
    geom: &MultiPolygon,
    _parent: Option<GeometryRef<'_>>,
    factory: &GeometryFactory,
) -> GeosResult<Option<Geometry>> {
    let mut trans_geom_list = Vec::with_capacity(geom.num_geometries());
    let parent_ref = Some(GeometryRef::MultiPolygon(geom));

    for p in geom.geometries() {
        let Some(transform_geom) = transformer.transform_polygon(p, parent_ref, factory)? else {
            continue;
        };
        if transform_geom.is_empty() {
            continue;
        }
        trans_geom_list.push(transform_geom);
    }

    if trans_geom_list.is_empty() {
        return Ok(Some(Geometry::MultiPolygon(
            factory.create_empty_multi_polygon(),
        )));
    }
    Ok(Some(factory.build_geometry(trans_geom_list)?))
}

/// Default `CurvePolygon` transformation (`GeometryTransformer::transformCurvePolygon`).
pub fn default_transform_curve_polygon<T: GeometryTransformer + ?Sized>(
    transformer: &mut T,
    geom: &CurvePolygon,
    _parent: Option<GeometryRef<'_>>,
    factory: &GeometryFactory,
) -> GeosResult<Option<Geometry>> {
    let parent_ref = Some(GeometryRef::CurvePolygon(geom));
    let opts = transformer.options();

    let transform_ring = |t: &mut T, ring: &Curve| -> GeosResult<Option<Geometry>> {
        match ring {
            Curve::CompoundCurve(cc) => t.transform_compound_curve(cc, parent_ref, factory),
            Curve::CircularString(cs) => t.transform_circular_string(cs, parent_ref, factory),
            Curve::LineString(ls) => t.transform_line_string(ls, parent_ref, factory),
            Curve::LinearRing(lr) => {
                t.transform_line_string(lr.as_line_string(), parent_ref, factory)
            }
        }
    };

    let shell = transform_ring(transformer, geom.exterior_ring())?;
    let mut is_all_valid_curves = matches!(
        &shell,
        Some(
            Geometry::LineString(_)
                | Geometry::LinearRing(_)
                | Geometry::CircularString(_)
                | Geometry::CompoundCurve(_)
        ) if !shell.as_ref().expect("Some").is_empty()
    );

    let mut holes: Vec<Curve> = Vec::with_capacity(geom.num_interior_rings());
    for hole_in in geom.interior_rings() {
        let Some(hole) = transform_ring(transformer, hole_in)? else {
            continue;
        };
        if hole.is_empty() {
            continue;
        }
        match hole {
            Geometry::LineString(g) => holes.push(Curve::LineString(g)),
            Geometry::LinearRing(g) => holes.push(Curve::LinearRing(g)),
            Geometry::CircularString(g) => holes.push(Curve::CircularString(g)),
            Geometry::CompoundCurve(g) => holes.push(Curve::CompoundCurve(g)),
            _ => {
                if opts.skip_transformed_invalid_interior_rings {
                    continue;
                }
                is_all_valid_curves = false;
            }
        }
    }

    if is_all_valid_curves {
        let shell_curve =
            Curve::try_from(shell.expect("validated non-empty curve shell")).expect("curve shell");
        return Ok(Some(Geometry::CurvePolygon(
            factory.create_curve_polygon(shell_curve, holes)?,
        )));
    }

    let mut components = Vec::with_capacity(holes.len() + 1);
    if let Some(s) = shell {
        components.push(s);
    }
    for h in holes {
        components.push(h.into());
    }
    Ok(Some(factory.build_geometry(components)?))
}

/// Default `MultiSurface` transformation (`GeometryTransformer::transformMultiSurface`).
pub fn default_transform_multi_surface<T: GeometryTransformer + ?Sized>(
    transformer: &mut T,
    geom: &MultiSurface,
    _parent: Option<GeometryRef<'_>>,
    factory: &GeometryFactory,
) -> GeosResult<Option<Geometry>> {
    let mut components = Vec::with_capacity(geom.num_geometries());
    for surface in geom.geometries() {
        let Some(transform_geom) =
            transformer.transform_ref_opt(surface.as_ref().as_geometry_ref(), factory)?
        else {
            continue;
        };
        if transform_geom.is_empty() {
            continue;
        }
        components.push(transform_geom);
    }

    if components.is_empty() {
        return Ok(Some(Geometry::MultiSurface(
            factory.create_empty_multi_surface(),
        )));
    }
    Ok(Some(factory.build_geometry(components)?))
}

/// Default `GeometryCollection` transformation (`GeometryTransformer::transformGeometryCollection`).
pub fn default_transform_geometry_collection<T: GeometryTransformer + ?Sized>(
    transformer: &mut T,
    geom: &GeometryCollection,
    _parent: Option<GeometryRef<'_>>,
    factory: &GeometryFactory,
) -> GeosResult<Option<Geometry>> {
    let opts = transformer.options();
    let mut trans_geom_list = Vec::with_capacity(geom.num_geometries());

    for sub in geom.geometries() {
        let Some(transform_geom) = transformer.transform_ref_opt(sub.as_ref(), factory)? else {
            continue;
        };
        if opts.prune_empty_geometry && transform_geom.is_empty() {
            continue;
        }
        trans_geom_list.push(transform_geom);
    }

    if opts.preserve_geometry_collection_type {
        Ok(Some(Geometry::GeometryCollection(
            factory.create_geometry_collection(trans_geom_list),
        )))
    } else {
        Ok(Some(factory.build_geometry(trans_geom_list)?))
    }
}

/// Identity [`GeometryTransformer`] copying a geometry with configurable [`TransformerOptions`].
#[derive(Debug, Clone, Copy, Default)]
pub struct IdentityTransformer {
    options: TransformerOptions,
}

impl IdentityTransformer {
    /// Creates an `IdentityTransformer` with default options.
    #[inline]
    pub fn new() -> Self {
        Self::default()
    }

    /// Creates an `IdentityTransformer` with custom options.
    #[inline]
    pub const fn with_options(options: TransformerOptions) -> Self {
        Self { options }
    }

    /// Sets `skip_transformed_invalid_interior_rings`.
    #[inline]
    pub fn set_skip_transformed_invalid_interior_rings(&mut self, skip: bool) {
        self.options.skip_transformed_invalid_interior_rings = skip;
    }
}

impl GeometryTransformer for IdentityTransformer {
    #[inline]
    fn options(&self) -> TransformerOptions {
        self.options
    }
}

/// Closure-backed [`GeometryTransformer`] overriding [`GeometryTransformer::transform_coordinates`].
pub struct FnCoordinateTransformer<F> {
    func: F,
    options: TransformerOptions,
}

impl<F> FnCoordinateTransformer<F>
where
    F: FnMut(&CoordinateSequence, GeometryRef<'_>) -> GeosResult<CoordinateSequence>,
{
    /// Creates a coordinate transformer using default [`TransformerOptions`].
    #[inline]
    pub fn new(func: F) -> Self {
        Self {
            func,
            options: TransformerOptions::default(),
        }
    }

    /// Configures custom [`TransformerOptions`].
    #[inline]
    pub fn with_options(mut self, options: TransformerOptions) -> Self {
        self.options = options;
        self
    }
}

impl<F> GeometryTransformer for FnCoordinateTransformer<F>
where
    F: FnMut(&CoordinateSequence, GeometryRef<'_>) -> GeosResult<CoordinateSequence>,
{
    #[inline]
    fn options(&self) -> TransformerOptions {
        self.options
    }

    fn transform_coordinates(
        &mut self,
        coords: &CoordinateSequence,
        parent: GeometryRef<'_>,
    ) -> GeosResult<CoordinateSequence> {
        (self.func)(coords, parent)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::geometry::GeometryTypeId;

    #[test]
    fn identity_transformer_preserves_empty_and_non_empty() {
        let gf = GeometryFactory::with_srid(4326);
        let empty_pt: Geometry = gf.create_empty_point(true, true).into();
        let mut t = IdentityTransformer::new();
        let out = t.transform(&empty_pt).unwrap();
        assert!(out.is_empty());
        assert!(out.has_z());
        assert!(out.has_m());
        assert_eq!(out.srid(), 4326);

        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(0.0, 4.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon_shell(shell).unwrap().into();
        let out_poly = t.transform(&poly).unwrap();
        assert!(poly.equals_identical(&out_poly));
        assert_eq!(out_poly.srid(), 4326);
    }

    #[test]
    fn collapsed_ring_downgrades_to_linestring_and_skip_invalid_hole_flag() {
        let gf = GeometryFactory::new();
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let small_hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(2.0, 3.0),
                CoordinateXY::new(3.0, 3.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon(shell, vec![small_hole]).unwrap().into();

        // Collapse any ring with <= 4 vertices into a 3-point closed sequence (downgraded to LineString)
        let collapse_small_hole = |coords: &CoordinateSequence, _parent: GeometryRef<'_>| {
            if coords.len() == 4 {
                Ok(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(2.0, 2.0),
                    CoordinateXY::new(3.0, 3.0),
                    CoordinateXY::new(2.0, 2.0),
                ]))
            } else {
                Ok(coords.clone())
            }
        };

        // Default (skip_transformed_invalid_interior_rings = false): polygon degrades to shell LinearRing
        let mut t_default = FnCoordinateTransformer::new(collapse_small_hole);
        let degraded = t_default.transform(&poly).unwrap();
        assert_eq!(degraded.geometry_type_id(), GeometryTypeId::LinearRing);

        // With skip_transformed_invalid_interior_rings = true: invalid hole skipped, Polygon kept
        let opts = TransformerOptions {
            skip_transformed_invalid_interior_rings: true,
            ..TransformerOptions::default()
        };
        let mut t_skip = FnCoordinateTransformer::new(collapse_small_hole).with_options(opts);
        let kept = t_skip.transform(&poly).unwrap();
        assert_eq!(kept.geometry_type_id(), GeometryTypeId::Polygon);
        assert_eq!(kept.as_polygon().unwrap().num_interior_rings(), 0);
    }

    #[test]
    fn multipolygon_with_all_empty_results_returns_empty_multipolygon() {
        struct DropAll;
        impl GeometryTransformer for DropAll {
            fn transform_polygon(
                &mut self,
                _geom: &Polygon,
                _parent: Option<GeometryRef<'_>>,
                _factory: &GeometryFactory,
            ) -> GeosResult<Option<Geometry>> {
                Ok(None)
            }
        }

        let gf = GeometryFactory::new();
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let mp: Geometry = gf
            .create_multi_polygon(vec![gf.create_polygon_shell(shell).unwrap()])
            .into();
        let out = DropAll.transform(&mp).unwrap();
        assert_eq!(out.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert!(out.is_empty());
    }
}

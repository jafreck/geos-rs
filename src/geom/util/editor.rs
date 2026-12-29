//! Geometry editing framework matching GEOS 3.15.1:
//! - [`GeometryEditorOperation`] (`GeometryEditorOperation.h`)
//! - [`GeometryEditor`] (`GeometryEditor.h/.cpp`)
//! - [`CoordinateOperation`] & [`CoordinateEditorOp`] (`CoordinateOperation.h/.cpp`)
//! - [`NoOpGeometryOperation`] (`NoOpGeometryOperation.h/.cpp`)

use crate::core::{CoordinateSequence, GeosError, GeosResult};

use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{Geometry, GeometryRef, GeometryTypeId};
use crate::geom::polygon::Polygon;

// ============================================================================
// GeometryEditorOperation
// ============================================================================

/// Specifies an edit operation applied to geometries during [`GeometryEditor`]
/// traversal (`geos::geom::util::GeometryEditorOperation`).
pub trait GeometryEditorOperation {
    /// Edits `geometry` using `factory`, returning a modified geometry (or `None`
    /// to indicate deletion / empty replacement).
    fn edit(
        &mut self,
        geometry: GeometryRef<'_>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>>;
}

// ============================================================================
// NoOpGeometryOperation
// ============================================================================

/// A [`GeometryEditorOperation`] that clones each geometry using the target
/// [`GeometryFactory`] without modification (`geos::geom::util::NoOpGeometryOperation`).
#[derive(Debug, Clone, Copy, Default)]
pub struct NoOpGeometryOperation;

impl GeometryEditorOperation for NoOpGeometryOperation {
    #[inline]
    fn edit(
        &mut self,
        geometry: GeometryRef<'_>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        Ok(Some(factory.create_geometry(&geometry.to_owned_geometry())))
    }
}

// ============================================================================
// CoordinateOperation
// ============================================================================

/// A coordinate-level edit operation modifying the [`CoordinateSequence`] of
/// `LinearRing`, `LineString`, and `Point` components (`geos::geom::util::CoordinateOperation`).
pub trait CoordinateOperation {
    /// Edits `coordinates` from `geometry`.
    ///
    /// Returning `Ok(None)` produces an empty geometry of `geometry`'s type (matching
    /// C++ `CoordinateOperation` returning `nullptr` into `factory->create*`).
    fn edit_coordinates(
        &mut self,
        coordinates: &CoordinateSequence,
        geometry: GeometryRef<'_>,
    ) -> GeosResult<Option<CoordinateSequence>>;
}

/// Adapter wrapping a [`CoordinateOperation`] as a [`GeometryEditorOperation`].
#[derive(Debug)]
pub struct CoordinateEditorOp<T>(pub T);

impl<T: CoordinateOperation> GeometryEditorOperation for CoordinateEditorOp<T> {
    fn edit(
        &mut self,
        geometry: GeometryRef<'_>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        match geometry {
            GeometryRef::LinearRing(ring) => {
                match self.0.edit_coordinates(ring.coordinates_ro(), geometry)? {
                    Some(new_coords) => Ok(Some(Geometry::LinearRing(
                        factory.create_linear_ring(new_coords)?,
                    ))),
                    None => Ok(Some(Geometry::LinearRing(
                        factory.create_empty_linear_ring(false, false),
                    ))),
                }
            }
            GeometryRef::LineString(line) => {
                match self.0.edit_coordinates(line.coordinates_ro(), geometry)? {
                    Some(new_coords) => Ok(Some(Geometry::LineString(
                        factory.create_line_string(new_coords)?,
                    ))),
                    None => Ok(Some(Geometry::LineString(
                        factory.create_empty_line_string(false, false),
                    ))),
                }
            }
            GeometryRef::Point(point) => {
                match self.0.edit_coordinates(point.coordinates_ro(), geometry)? {
                    Some(new_coords) => Ok(Some(Geometry::Point(
                        factory.create_point_from_sequence(new_coords)?,
                    ))),
                    None => Ok(Some(Geometry::Point(
                        factory.create_empty_point(false, false),
                    ))),
                }
            }
            other => Ok(Some(other.to_owned_geometry())),
        }
    }
}

// ============================================================================
// GeometryEditor
// ============================================================================

/// Traverses an immutable [`Geometry`] and builds a modified [`Geometry`] with
/// the same overall structure using a [`GeometryEditorOperation`]
/// (`geos::geom::util::GeometryEditor`).
#[derive(Debug, Clone, Copy, Default)]
pub struct GeometryEditor {
    factory: Option<GeometryFactory>,
}

impl GeometryEditor {
    /// Creates a `GeometryEditor` using the input geometry's own [`GeometryFactory`].
    #[inline]
    pub const fn new() -> Self {
        Self { factory: None }
    }

    /// Creates a `GeometryEditor` constructing edited geometries with `factory`.
    #[inline]
    pub const fn with_factory(factory: GeometryFactory) -> Self {
        Self {
            factory: Some(factory),
        }
    }

    /// Edits `geometry` with `operation`, always returning a [`Geometry`].
    pub fn edit(
        &self,
        geometry: &Geometry,
        operation: &mut (impl GeometryEditorOperation + ?Sized),
    ) -> GeosResult<Geometry> {
        self.edit_ref(geometry.as_ref(), operation)
    }

    /// Edits `geometry` with a [`CoordinateOperation`].
    pub fn edit_coordinates(
        &self,
        geometry: &Geometry,
        operation: &mut impl CoordinateOperation,
    ) -> GeosResult<Geometry> {
        let mut adapter = CoordinateEditorOp(operation);
        self.edit_ref(geometry.as_ref(), &mut adapter)
    }

    /// Edits a borrowed [`GeometryRef`] with `operation`.
    pub fn edit_ref(
        &self,
        geometry: GeometryRef<'_>,
        operation: &mut (impl GeometryEditorOperation + ?Sized),
    ) -> GeosResult<Geometry> {
        if geometry.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }
        let factory = self.factory.unwrap_or_else(|| geometry.factory());
        self.edit_with_factory(geometry, operation, &factory)
    }

    fn edit_with_factory(
        &self,
        geometry: GeometryRef<'_>,
        operation: &mut (impl GeometryEditorOperation + ?Sized),
        factory: &GeometryFactory,
    ) -> GeosResult<Geometry> {
        if geometry.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }

        match geometry {
            GeometryRef::MultiPoint(_)
            | GeometryRef::MultiLineString(_)
            | GeometryRef::MultiPolygon(_)
            | GeometryRef::GeometryCollection(_) => {
                self.edit_geometry_collection(geometry, operation, factory)
            }
            GeometryRef::Polygon(poly) => self.edit_polygon(poly, operation, factory),
            GeometryRef::Point(_) | GeometryRef::LineString(_) | GeometryRef::LinearRing(_) => {
                match operation.edit(geometry, factory)? {
                    Some(g) => Ok(g),
                    None => factory.create_empty_geometry(
                        geometry.geometry_type_id(),
                        geometry.has_z(),
                        geometry.has_m(),
                    ),
                }
            }
            GeometryRef::CircularString(_)
            | GeometryRef::CompoundCurve(_)
            | GeometryRef::CurvePolygon(_)
            | GeometryRef::MultiCurve(_)
            | GeometryRef::MultiSurface(_) => Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            )),
        }
    }

    fn edit_polygon(
        &self,
        polygon: &Polygon,
        operation: &mut (impl GeometryEditorOperation + ?Sized),
        factory: &GeometryFactory,
    ) -> GeosResult<Geometry> {
        let Some(edited) = operation.edit(GeometryRef::Polygon(polygon), factory)? else {
            return Ok(Geometry::Polygon(
                factory.create_empty_polygon(polygon.has_z(), polygon.has_m()),
            ));
        };

        let new_polygon = match edited {
            Geometry::Polygon(p) => p,
            other => {
                return Err(GeosError::illegal_argument(format!(
                    "GeometryEditorOperation must return a Polygon for a Polygon input, got {}",
                    other.geometry_type()
                )));
            }
        };

        if new_polygon.is_empty() {
            if new_polygon.factory() != *factory {
                return Ok(Geometry::Polygon(
                    factory.create_empty_polygon(polygon.has_z(), polygon.has_m()),
                ));
            }
            return Ok(Geometry::Polygon(new_polygon));
        }

        let shell_geom = self.edit_with_factory(
            GeometryRef::LinearRing(new_polygon.exterior_ring()),
            operation,
            factory,
        )?;
        let shell = match shell_geom {
            Geometry::LinearRing(lr) => lr,
            other => {
                return Err(GeosError::illegal_argument(format!(
                    "GeometryEditorOperation must return a LinearRing for a polygon shell, got {}",
                    other.geometry_type()
                )));
            }
        };

        if shell.is_empty() {
            return Ok(Geometry::Polygon(
                factory.create_empty_polygon(polygon.has_z(), polygon.has_m()),
            ));
        }

        let mut holes = Vec::with_capacity(new_polygon.num_interior_rings());
        for hole_in in new_polygon.interior_rings() {
            let hole_geom =
                self.edit_with_factory(GeometryRef::LinearRing(hole_in), operation, factory)?;
            let hole = match hole_geom {
                Geometry::LinearRing(lr) => lr,
                other => {
                    return Err(GeosError::illegal_argument(format!(
                        "GeometryEditorOperation must return a LinearRing for a polygon hole, got {}",
                        other.geometry_type()
                    )));
                }
            };
            if hole.is_empty() {
                continue;
            }
            holes.push(hole);
        }

        Ok(Geometry::Polygon(factory.create_polygon(shell, holes)?))
    }

    fn edit_geometry_collection(
        &self,
        collection: GeometryRef<'_>,
        operation: &mut (impl GeometryEditorOperation + ?Sized),
        factory: &GeometryFactory,
    ) -> GeosResult<Geometry> {
        let Some(new_collection) = operation.edit(collection, factory)? else {
            return factory.create_empty_geometry(
                collection.geometry_type_id(),
                collection.has_z(),
                collection.has_m(),
            );
        };

        let mut geometries = Vec::with_capacity(new_collection.num_geometries());
        for i in 0..new_collection.num_geometries() {
            if let Some(sub) = new_collection.geometry_n(i) {
                let edited = self.edit_with_factory(sub, operation, factory)?;
                if edited.is_empty() {
                    continue;
                }
                geometries.push(edited);
            }
        }

        match new_collection.geometry_type_id() {
            GeometryTypeId::MultiPoint => Ok(Geometry::MultiPoint(
                factory.create_multi_point_from_geometries(geometries)?,
            )),
            GeometryTypeId::MultiLineString => Ok(Geometry::MultiLineString(
                factory.create_multi_line_string_from_geometries(geometries)?,
            )),
            GeometryTypeId::MultiPolygon => Ok(Geometry::MultiPolygon(
                factory.create_multi_polygon_from_geometries(geometries)?,
            )),
            _ => Ok(Geometry::GeometryCollection(
                factory.create_geometry_collection(geometries),
            )),
        }
    }
}

impl<T: CoordinateOperation + ?Sized> CoordinateOperation for &mut T {
    fn edit_coordinates(
        &mut self,
        coordinates: &CoordinateSequence,
        geometry: GeometryRef<'_>,
    ) -> GeosResult<Option<CoordinateSequence>> {
        (**self).edit_coordinates(coordinates, geometry)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateXY, PrecisionModel};

    #[test]
    fn noop_editor_clones_and_adopts_target_factory() {
        let gf1 = GeometryFactory::with_srid(4326);
        let gf2 = GeometryFactory::with_precision_and_srid(PrecisionModel::fixed(10.0), 3857);
        let shell = gf1
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(0.0, 4.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let poly: Geometry = gf1.create_polygon_shell(shell).unwrap().into();

        let editor = GeometryEditor::with_factory(gf2);
        let edited = editor.edit(&poly, &mut NoOpGeometryOperation).unwrap();
        assert_eq!(edited.srid(), 3857);
        assert_eq!(edited.precision_model(), &PrecisionModel::fixed(10.0));
        assert!(poly.equals_identical(&edited));
    }

    #[test]
    fn coordinate_operation_can_delete_hole_and_collapse_polygon() {
        struct DropSmallRings;
        impl CoordinateOperation for DropSmallRings {
            fn edit_coordinates(
                &mut self,
                coordinates: &CoordinateSequence,
                _geometry: GeometryRef<'_>,
            ) -> GeosResult<Option<CoordinateSequence>> {
                if coordinates.len() <= 4 {
                    Ok(None)
                } else {
                    Ok(Some(coordinates.clone()))
                }
            }
        }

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
        let tri_hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(2.0, 3.0),
                CoordinateXY::new(3.0, 2.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        let poly: Geometry = gf
            .create_polygon(shell, vec![tri_hole.clone()])
            .unwrap()
            .into();

        let editor = GeometryEditor::new();
        let mut op = DropSmallRings;
        let out = editor.edit_coordinates(&poly, &mut op).unwrap();
        let out_poly = out.as_polygon().unwrap();
        assert!(!out_poly.is_empty());
        assert_eq!(out_poly.num_interior_rings(), 0);

        // When shell itself becomes empty, the polygon becomes empty and is pruned from MultiPolygon
        let tri_poly = gf.create_polygon_shell(tri_hole).unwrap();
        let mp: Geometry = gf
            .create_multi_polygon(vec![out_poly.clone(), tri_poly])
            .into();
        let out_mp = editor.edit_coordinates(&mp, &mut op).unwrap();
        assert_eq!(out_mp.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert_eq!(out_mp.num_geometries(), 1);
    }

    #[test]
    fn coordinate_operation_none_produces_2d_empty_line_ring_and_point() {
        use crate::geom::util::RepeatedPointRemover;

        struct ReturnNone;
        impl CoordinateOperation for ReturnNone {
            fn edit_coordinates(
                &mut self,
                _coordinates: &CoordinateSequence,
                _geometry: GeometryRef<'_>,
            ) -> GeosResult<Option<CoordinateSequence>> {
                Ok(None)
            }
        }

        let gf = GeometryFactory::new();
        let editor = GeometryEditor::new();
        let mut op = ReturnNone;

        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
            ]))
            .unwrap()
            .into();
        let empty_line = editor.edit_coordinates(&line, &mut op).unwrap();
        assert_eq!(empty_line.geometry_type_id(), GeometryTypeId::LineString);
        assert!(empty_line.is_empty());
        assert!(!empty_line.has_z());
        assert!(!empty_line.has_m());
        assert_eq!(empty_line.coordinate_dimension(), 2);

        let ring: Geometry = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let empty_ring = editor.edit_coordinates(&ring, &mut op).unwrap();
        assert_eq!(empty_ring.geometry_type_id(), GeometryTypeId::LinearRing);
        assert!(empty_ring.is_empty());
        assert!(!empty_ring.has_z());
        assert!(!empty_ring.has_m());
        assert_eq!(empty_ring.coordinate_dimension(), 2);

        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let empty_pt = editor.edit_coordinates(&pt, &mut op).unwrap();
        assert_eq!(empty_pt.geometry_type_id(), GeometryTypeId::Point);
        assert!(empty_pt.is_empty());
        assert!(!empty_pt.has_z());
        assert!(!empty_pt.has_m());
        assert_eq!(empty_pt.coordinate_dimension(), 2);

        // Regression test: collapsing a 2D LineString via RepeatedPointRemover produces 2D EMPTY
        let short_line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.1, 0.0),
                CoordinateXY::new(0.2, 0.0),
            ]))
            .unwrap()
            .into();
        let collapsed = RepeatedPointRemover::remove_repeated_points(&short_line, 1.0).unwrap();
        assert_eq!(collapsed.geometry_type_id(), GeometryTypeId::LineString);
        assert!(collapsed.is_empty());
        assert!(!collapsed.has_z());
        assert!(!collapsed.has_m());
        assert_eq!(collapsed.coordinate_dimension(), 2);
    }
}

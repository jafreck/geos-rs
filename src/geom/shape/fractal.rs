//! Space-filling fractal curve encoders and decoders matching GEOS 3.15.1:
//! - [`HilbertCode`] (`include/geos/shape/fractal/HilbertCode.h`,
//!   `src/shape/fractal/HilbertCode.cpp`)
//! - [`HilbertEncoder`] (`include/geos/shape/fractal/HilbertEncoder.h`,
//!   `src/shape/fractal/HilbertEncoder.cpp`)
//! - [`MortonCode`] (`include/geos/shape/fractal/MortonCode.h`,
//!   `src/shape/fractal/MortonCode.cpp`)

use crate::core::{Coordinate, Envelope, GeosError, GeosResult};

use crate::geom::geometry::{Geometry, GeometryRef};

// ============================================================================
// HilbertCode
// ============================================================================

/// Encodes and decodes 2D integer grid points along finite planar Hilbert curves
/// for levels `0..=16` (`geos::shape::fractal::HilbertCode`).
pub struct HilbertCode;

impl HilbertCode {
    /// Maximum curve level representable in 32-bit codes (`16`).
    pub const MAX_LEVEL: u32 = 16;

    /// Returns the number of points in the curve for `level` (`2^(2 * level)`),
    /// saturating to `u32::MAX` at `level >= 16`.
    #[inline]
    pub fn level_size(level: u32) -> u32 {
        if level >= 16 {
            u32::MAX
        } else {
            1u32 << (2 * level)
        }
    }

    /// Returns the exact 64-bit number of points in the curve for `level` (`2^(2 * level)`).
    #[inline]
    pub fn level_size_u64(level: u32) -> u64 {
        if level > Self::MAX_LEVEL {
            0
        } else {
            1u64 << (2 * level)
        }
    }

    /// Returns the maximum ordinate value (`2^level - 1`) for points in the curve at `level`.
    #[inline]
    pub fn max_ordinate(level: u32) -> u32 {
        if level >= 32 {
            u32::MAX
        } else {
            ((1u64 << level) - 1) as u32
        }
    }

    /// Returns the smallest Hilbert curve level containing at least `num_points` points.
    pub fn level(num_points: u32) -> u32 {
        if num_points <= 1 {
            return 0;
        }
        let pow2 = (f64::from(num_points).ln() / 2.0_f64.ln()) as u32;
        let mut lvl = pow2 / 2;
        let size = 1u64 << (2 * lvl);
        if size < u64::from(num_points) {
            lvl += 1;
        }
        lvl
    }

    /// Decodes Hilbert curve index `i` at `level` into a grid [`Coordinate`].
    ///
    /// Returns [`GeosError::IllegalArgument`] if `level > Self::MAX_LEVEL`.
    pub fn decode(level: u32, mut i: u32) -> GeosResult<Coordinate> {
        Self::check_level(level)?;
        if level == 0 {
            return Ok(Coordinate::new(0.0, 0.0));
        }
        i <<= 32 - 2 * level;

        let i0 = Self::deinterleave(i);
        let i1 = Self::deinterleave(i >> 1);

        let t0 = (i0 | i1) ^ 0xFFFF;
        let t1 = i0 & i1;

        let prefix_t0 = Self::prefix_scan(t0);
        let prefix_t1 = Self::prefix_scan(t1);

        let a = ((i0 ^ 0xFFFF) & prefix_t1) | (i0 & prefix_t0);

        let x = f64::from((a ^ i1) >> (16 - level));
        let y = f64::from((a ^ i0 ^ i1) >> (16 - level));
        Ok(Coordinate::new(x, y))
    }

    /// Encodes grid coordinates `(x, y)` into a Hilbert curve index at `level`.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `level > Self::MAX_LEVEL`.
    pub fn encode(level: u32, mut x: u32, mut y: u32) -> GeosResult<u32> {
        Self::check_level(level)?;
        if level == 0 {
            return Ok(0);
        }
        x <<= 16 - level;
        y <<= 16 - level;

        let (mut ca, mut cb, mut cc, mut cd);

        // Initial prefix scan round, prime with x and y
        {
            let a = x ^ y;
            let b = 0xFFFF ^ a;
            let c = 0xFFFF ^ (x | y);
            let d = x & (y ^ 0xFFFF);

            ca = a | (b >> 1);
            cb = (a >> 1) ^ a;

            cc = ((c >> 1) ^ (b & (d >> 1))) ^ c;
            cd = ((a & (c >> 1)) ^ (d >> 1)) ^ d;
        }

        {
            let (a, b, c, d) = (ca, cb, cc, cd);
            ca = (a & (a >> 2)) ^ (b & (b >> 2));
            cb = (a & (b >> 2)) ^ (b & ((a ^ b) >> 2));

            cc ^= (a & (c >> 2)) ^ (b & (d >> 2));
            cd ^= (b & (c >> 2)) ^ ((a ^ b) & (d >> 2));
        }

        {
            let (a, b, c, d) = (ca, cb, cc, cd);
            ca = (a & (a >> 4)) ^ (b & (b >> 4));
            cb = (a & (b >> 4)) ^ (b & ((a ^ b) >> 4));

            cc ^= (a & (c >> 4)) ^ (b & (d >> 4));
            cd ^= (b & (c >> 4)) ^ ((a ^ b) & (d >> 4));
        }

        // Final round and projection
        {
            let (a, b, c, d) = (ca, cb, cc, cd);
            cc ^= (a & (c >> 8)) ^ (b & (d >> 8));
            cd ^= (b & (c >> 8)) ^ ((a ^ b) & (d >> 8));
        }

        // Undo transformation prefix scan
        let a = cc ^ (cc >> 1);
        let b = cd ^ (cd >> 1);

        // Recover index bits
        let i0 = x ^ y;
        let i1 = b | (0xFFFF ^ (i0 | a));

        Ok(((Self::interleave(i1) << 1) | Self::interleave(i0)) >> (32 - 2 * level))
    }

    #[inline]
    fn check_level(level: u32) -> GeosResult<()> {
        if level > Self::MAX_LEVEL {
            return Err(GeosError::illegal_argument("Level out of range"));
        }
        Ok(())
    }

    #[inline]
    fn deinterleave(mut x: u32) -> u32 {
        x &= 0x5555_5555;
        x = (x | (x >> 1)) & 0x3333_3333;
        x = (x | (x >> 2)) & 0x0F0F_0F0F;
        x = (x | (x >> 4)) & 0x00FF_00FF;
        x = (x | (x >> 8)) & 0x0000_FFFF;
        x
    }

    #[inline]
    fn interleave(mut x: u32) -> u32 {
        x = (x | (x << 8)) & 0x00FF_00FF;
        x = (x | (x << 4)) & 0x0F0F_0F0F;
        x = (x | (x << 2)) & 0x3333_3333;
        x = (x | (x << 1)) & 0x5555_5555;
        x
    }

    #[inline]
    fn prefix_scan(mut x: u32) -> u32 {
        x = (x >> 8) ^ x;
        x = (x >> 4) ^ x;
        x = (x >> 2) ^ x;
        x = (x >> 1) ^ x;
        x
    }
}

// ============================================================================
// HilbertEncoder
// ============================================================================

/// Encodes bounding [`Envelope`]s relative to an overall spatial extent using a
/// Hilbert curve (`geos::shape::fractal::HilbertEncoder`).
#[derive(Debug, Clone, Copy)]
pub struct HilbertEncoder {
    level: u32,
    minx: f64,
    miny: f64,
    stride_x: f64,
    stride_y: f64,
}

impl HilbertEncoder {
    /// Creates a `HilbertEncoder` at `level` (`0..=16`) over `extent`.
    pub fn new(level: u32, extent: &Envelope) -> GeosResult<Self> {
        HilbertCode::check_level(level)?;
        let hside = ((1u64 << level) - 1) as f64;
        let minx = extent.min_x();
        let stride_x = extent.width() / hside;
        let miny = extent.min_y();
        let stride_y = extent.height() / hside;
        Ok(Self {
            level,
            minx,
            miny,
            stride_x,
            stride_y,
        })
    }

    /// Encodes the centre of `env` into a Hilbert code in `[0, 2^(2 * level) - 1]`.
    pub fn encode(&self, env: &Envelope) -> u32 {
        let midx = env.width() / 2.0 + env.min_x();
        let mut x = 0u32;
        if midx > self.minx && self.stride_x != 0.0 {
            x = ((midx - self.minx) / self.stride_x) as u32;
        }

        let midy = env.height() / 2.0 + env.min_y();
        let mut y = 0u32;
        if midy > self.miny && self.stride_y != 0.0 {
            y = ((midy - self.miny) / self.stride_y) as u32;
        }

        HilbertCode::encode(self.level, x, y).expect("level validated in constructor")
    }

    /// Computes the combined bounding [`Envelope`] of an iterator of geometries.
    pub fn get_envelope<'a>(geoms: impl IntoIterator<Item = GeometryRef<'a>>) -> Envelope {
        let mut extent = Envelope::NULL;
        for g in geoms {
            extent.expand_to_include_envelope(g.envelope_internal());
        }
        extent
    }

    /// Sorts `geoms` in place in descending level-12 Hilbert curve order
    /// (matching GEOS `HilbertEncoder::sort`).
    pub fn sort(geoms: &mut [Geometry]) {
        Self::sort_by_envelope(geoms, Geometry::envelope_internal);
    }

    /// Sorts any slice of items with associated [`Envelope`]s in descending
    /// level-12 Hilbert curve order.
    pub fn sort_by_envelope<T, F>(items: &mut [T], env_fn: F)
    where
        F: Fn(&T) -> &Envelope,
    {
        if items.len() <= 1 {
            return;
        }
        let mut extent = Envelope::NULL;
        for item in items.iter() {
            extent.expand_to_include_envelope(env_fn(item));
        }
        let encoder = Self::new(12, &extent).expect("level 12 <= MAX_LEVEL");
        items.sort_by(|a, b| {
            let ca = encoder.encode(env_fn(a));
            let cb = encoder.encode(env_fn(b));
            cb.cmp(&ca)
        });
    }
}

// ============================================================================
// MortonCode
// ============================================================================

/// Encodes and decodes 2D integer grid points along the planar Morton (Z-order)
/// curve for levels `0..=16` (`geos::shape::fractal::MortonCode`).
pub struct MortonCode;

impl MortonCode {
    /// Maximum curve level representable in 32-bit codes (`16`).
    pub const MAX_LEVEL: u32 = 16;

    /// Returns the number of points in the curve for `level` (`2^(2 * level)`),
    /// saturating to `u32::MAX` at `level == 16`.
    pub fn level_size(level: u32) -> GeosResult<u32> {
        Self::check_level(level)?;
        if level >= 16 {
            Ok(u32::MAX)
        } else {
            Ok(1u32 << (2 * level))
        }
    }

    /// Returns the maximum ordinate value (`2^level - 1`) for points at `level`.
    pub fn max_ordinate(level: u32) -> GeosResult<u32> {
        Self::check_level(level)?;
        Ok(((1u64 << level) - 1) as u32)
    }

    /// Returns the smallest Morton curve level containing at least `num_points` points.
    pub fn level(num_points: u32) -> u32 {
        if num_points <= 1 {
            return 0;
        }
        let pow2 = (f64::from(num_points).ln() / 2.0_f64.ln()) as u32;
        let mut lvl = pow2 / 2;
        let sz = 1u64 << (2 * lvl);
        if sz < u64::from(num_points) {
            lvl += 1;
        }
        lvl
    }

    /// Computes the Morton code for integer point `(x, y)`.
    #[inline]
    pub fn encode(x: i32, y: i32) -> u32 {
        Self::encode_u32(x as u32, y as u32)
    }

    /// Computes the Morton code for unsigned grid coordinates `(x, y)`.
    #[inline]
    pub fn encode_u32(x: u32, y: u32) -> u32 {
        (Self::interleave(y) << 1) + Self::interleave(x)
    }

    /// Decodes a Morton code index back into its 2D grid [`Coordinate`].
    #[inline]
    pub fn decode(index: u32) -> Coordinate {
        let x = f64::from(Self::deinterleave(index));
        let y = f64::from(Self::deinterleave(index >> 1));
        Coordinate::new(x, y)
    }

    #[inline]
    fn check_level(level: u32) -> GeosResult<()> {
        if level > Self::MAX_LEVEL {
            return Err(GeosError::illegal_argument("Level not in range"));
        }
        Ok(())
    }

    #[inline]
    fn interleave(mut x: u32) -> u32 {
        x &= 0x0000_FFFF;
        x = (x ^ (x << 8)) & 0x00FF_00FF;
        x = (x ^ (x << 4)) & 0x0F0F_0F0F;
        x = (x ^ (x << 2)) & 0x3333_3333;
        x = (x ^ (x << 1)) & 0x5555_5555;
        x
    }

    #[inline]
    fn deinterleave(mut x: u32) -> u32 {
        x &= 0x5555_5555;
        x = (x | (x >> 1)) & 0x3333_3333;
        x = (x | (x >> 2)) & 0x0F0F_0F0F;
        x = (x | (x >> 4)) & 0x00FF_00FF;
        x = (x | (x >> 8)) & 0x0000_FFFF;
        x
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::factory::GeometryFactory;

    #[test]
    fn hilbert_code_roundtrip_and_known_values() {
        // Level 0
        assert_eq!(HilbertCode::encode(0, 0, 0).unwrap(), 0);
        assert_eq!(
            HilbertCode::decode(0, 0).unwrap(),
            Coordinate::new(0.0, 0.0)
        );

        // Out of range level errors cleanly
        assert!(HilbertCode::encode(17, 0, 0).is_err());
        assert!(HilbertCode::decode(17, 0).is_err());

        // Level 1: (0,0)->0, (0,1)->1, (1,1)->2, (1,0)->3
        assert_eq!(HilbertCode::encode(1, 0, 0).unwrap(), 0);
        assert_eq!(HilbertCode::encode(1, 0, 1).unwrap(), 1);
        assert_eq!(HilbertCode::encode(1, 1, 1).unwrap(), 2);
        assert_eq!(HilbertCode::encode(1, 1, 0).unwrap(), 3);

        // Exhaustive bijection and locality check for levels 1..=5
        for level in 1..=5 {
            let size = HilbertCode::level_size(level);
            let mut prev: Option<Coordinate> = None;
            for i in 0..size {
                let c = HilbertCode::decode(level, i).unwrap();
                let code = HilbertCode::encode(level, c.x as u32, c.y as u32).unwrap();
                assert_eq!(code, i);
                if let Some(p) = prev {
                    // Consecutive Hilbert curve points are Manhattan distance 1 apart
                    let manhattan = (c.x - p.x).abs() + (c.y - p.y).abs();
                    assert_eq!(manhattan, 1.0);
                }
                prev = Some(c);
            }
        }

        // Level 16 extremes
        let max_ord = HilbertCode::max_ordinate(16);
        assert_eq!(max_ord, 65535);
        let c_max = HilbertCode::decode(16, u32::MAX).unwrap();
        assert_eq!(
            HilbertCode::encode(16, c_max.x as u32, c_max.y as u32).unwrap(),
            u32::MAX
        );

        // level() helper
        assert_eq!(HilbertCode::level(1), 0);
        assert_eq!(HilbertCode::level(4), 1);
        assert_eq!(HilbertCode::level(5), 2);
        assert_eq!(HilbertCode::level(16), 2);
        assert_eq!(HilbertCode::level(17), 3);
    }

    #[test]
    fn hilbert_encoder_encode_and_sort() {
        let gf = GeometryFactory::new();
        let extent = Envelope::from_xy(0.0, 100.0, 0.0, 100.0);
        let enc = HilbertEncoder::new(16, &extent).unwrap();

        let c_origin = enc.encode(&Envelope::from_xy(0.0, 0.0, 0.0, 0.0));
        let c_far = enc.encode(&Envelope::from_xy(100.0, 100.0, 0.0, 0.0));
        assert_eq!(c_origin, 0);
        assert_eq!(c_far, u32::MAX);

        // Sort orders by descending level-12 Hilbert code
        let mut geoms: Vec<Geometry> = vec![
            gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into(),
            gf.create_point_xy(CoordinateXY::new(100.0, 0.0)).into(),
            gf.create_point_xy(CoordinateXY::new(50.0, 50.0)).into(),
        ];
        HilbertEncoder::sort(&mut geoms);
        let enc12 = HilbertEncoder::new(12, &extent).unwrap();
        let codes: Vec<u32> = geoms
            .iter()
            .map(|g| enc12.encode(g.envelope_internal()))
            .collect();
        assert!(codes[0] >= codes[1] && codes[1] >= codes[2]);
    }

    #[test]
    fn morton_code_roundtrip_and_level_helpers() {
        assert_eq!(MortonCode::encode(0, 0), 0);
        assert_eq!(MortonCode::encode(1, 0), 1);
        assert_eq!(MortonCode::encode(0, 1), 2);
        assert_eq!(MortonCode::encode(1, 1), 3);
        assert_eq!(MortonCode::encode(2, 0), 4);
        assert_eq!(MortonCode::encode(3, 3), 15);

        for x in 0..32 {
            for y in 0..32 {
                let code = MortonCode::encode(x, y);
                let decoded = MortonCode::decode(code);
                assert_eq!(decoded, Coordinate::new(f64::from(x), f64::from(y)));
            }
        }

        // Max 16-bit ordinates
        let max_code = MortonCode::encode(65535, 65535);
        assert_eq!(max_code, u32::MAX);
        assert_eq!(
            MortonCode::decode(max_code),
            Coordinate::new(65535.0, 65535.0)
        );

        assert_eq!(MortonCode::level_size(2).unwrap(), 16);
        assert_eq!(MortonCode::max_ordinate(16).unwrap(), 65535);
        assert!(MortonCode::level_size(17).is_err());
        assert!(MortonCode::max_ordinate(17).is_err());
        assert_eq!(MortonCode::level(16), 2);
        assert_eq!(MortonCode::level(17), 3);
    }
}

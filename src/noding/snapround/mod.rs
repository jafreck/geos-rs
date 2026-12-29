//! Exact snap-rounding noding matching GEOS 3.15.1 (`geos::noding::snapround`):
//! - [`HotPixel`] & [`HotPixelIndex`] ([`hot_pixel`])
//! - [`MCIndexPointSnapper`], [`MCIndexSnapRounder`],
//!   [`SnapRoundingIntersectionAdder`], & [`SnapRoundingNoder`] ([`snap_rounder`])

pub mod hot_pixel;
pub mod snap_rounder;

pub use hot_pixel::{HotPixel, HotPixelIndex};
pub use snap_rounder::{
    MCIndexPointSnapper, MCIndexSnapRounder, SnapRoundingIntersectionAdder, SnapRoundingNoder,
};

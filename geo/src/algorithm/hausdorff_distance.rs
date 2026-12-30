use crate::CoordsIter;
use crate::GeoFloat;
use crate::algorithm::{Distance, Euclidean};
use geo_types::{Coord, Point};
use num_traits::Bounded;

/// Determine the distance between two geometries using the [Hausdorff distance formula].
///
/// Hausdorff distance is used to compare two point sets. It measures the maximum euclidean
/// distance of a point in one set to the nearest point in another set. Hausdorff distance
/// is often used to measure the amount of mismatch between two sets.
///
/// [Hausdorff distance formula]: https://en.wikipedia.org/wiki/Hausdorff_distance
pub trait HausdorffDistance<T>
where
    T: GeoFloat,
{
    fn hausdorff_distance<Rhs>(&self, rhs: &Rhs) -> T
    where
        Rhs: CoordsIter<Scalar = T>;
}

impl<T, G> HausdorffDistance<T> for G
where
    T: GeoFloat,
    G: CoordsIter<Scalar = T>,
{
    fn hausdorff_distance<Rhs>(&self, rhs: &Rhs) -> T
    where
        Rhs: CoordsIter<Scalar = T>,
    {
        let lhs: Vec<_> = self.coords_iter().collect();
        let rhs: Vec<_> = rhs.coords_iter().collect();

        let lhs_to_rhs = directed_hausdorff_distance(&lhs, &rhs, <T as Bounded>::min_value());
        directed_hausdorff_distance(&rhs, &lhs, lhs_to_rhs)
    }
}

/// Returns the greatest distance from a coord in `from` to its nearest coord in `to`, or `max` if
/// that is larger.
///
/// A search stops as soon as it finds a coord within `max`, because `coord` can no longer raise the
/// result ([early break]). It starts at the previous match and works outwards in both directions,
/// because consecutive coords are usually close together ([local start search]). The worst case is
/// still `from.len() * to.len()` distances.
///
/// [early break]: https://doi.org/10.1109/TPAMI.2015.2408351
/// [local start search]: https://doi.org/10.1016/j.patcog.2017.02.013
fn directed_hausdorff_distance<T: GeoFloat>(from: &[Coord<T>], to: &[Coord<T>], mut max: T) -> T {
    let mut nearest = 0;
    for &coord in from {
        let start = nearest;
        let mut min = <T as Bounded>::max_value();
        'search: for step in 0..to.len() {
            // An index below 0 wraps around to one that is out of bounds, so `get` skips it
            for i in [start + step, start.wrapping_sub(step + 1)] {
                let Some(&candidate) = to.get(i) else {
                    continue;
                };
                let distance = Euclidean.distance(coord, candidate);
                if distance < min {
                    min = distance;
                    nearest = i;
                    if min <= max {
                        break 'search;
                    }
                }
            }
        }
        max = max.max(min);
    }
    max
}

// ┌───────────────────────────┐
// │ Implementations for Coord │
// └───────────────────────────┘

impl<T> HausdorffDistance<T> for Coord<T>
where
    T: GeoFloat,
{
    fn hausdorff_distance<Rhs>(&self, rhs: &Rhs) -> T
    where
        Rhs: CoordsIter<Scalar = T>,
    {
        Point::from(*self).hausdorff_distance(rhs)
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use crate::{LineString, MultiPoint, MultiPolygon, line_string, polygon};
    use rand::{RngExt, SeedableRng};

    #[test]
    fn hd_mpnt_mpnt() {
        let p1: MultiPoint<_> = vec![(0., 0.), (1., 2.)].into();
        let p2: MultiPoint<_> = vec![(2., 3.), (1., 2.)].into();
        assert_relative_eq!(p1.hausdorff_distance(&p2), 2.236068, epsilon = 1.0e-6);
    }

    #[test]
    fn hd_mpnt_poly() {
        let p1: MultiPoint<_> = vec![(0., 0.), (1., 2.)].into();
        let poly = polygon![
        (x: 1., y: -3.1), (x: 3.7, y: 2.7),
        (x: 0.9, y: 7.6), (x: -4.8, y: 6.7),
        (x: -7.5, y: 0.9), (x: -4.7, y: -4.),
        (x: 1., y: -3.1)
        ];

        assert_relative_eq!(p1.hausdorff_distance(&poly), 7.553807, epsilon = 1.0e-6)
    }

    #[test]
    fn hd_mpnt_lns() {
        let p1: MultiPoint<_> = vec![(0., 0.), (1., 2.)].into();
        let lns = line_string![
        (x: 1., y: -3.1), (x: 3.7, y: 2.7),
        (x: 0.9, y: 7.6), (x: -4.8, y: 6.7),
        (x: -7.5, y: 0.9), (x: -4.7, y: -4.),
        (x: 1., y: -3.1)
        ];

        assert_relative_eq!(p1.hausdorff_distance(&lns), 7.553807, epsilon = 1.0e-6)
    }

    #[test]
    fn hd_mpnt_mply() {
        let p1: MultiPoint<_> = vec![(0., 0.), (1., 2.)].into();
        let multi_polygon = MultiPolygon::new(vec![
            polygon![
              (x: 0.0f32, y: 0.0),
              (x: 2.0, y: 0.0),
              (x: 2.0, y: 1.0),
              (x: 0.0, y: 1.0),
            ],
            polygon![
              (x: 1.0, y: 1.0),
              (x: -2.0, y: 1.0),
              (x: -2.0, y: -1.0),
              (x: 1.0, y: -1.0),
            ],
        ]);

        assert_relative_eq!(
            p1.hausdorff_distance(&multi_polygon),
            2.236068,
            epsilon = 1.0e-6
        )
    }

    fn exhaustive_hausdorff_distance<T: GeoFloat>(a: &[Coord<T>], b: &[Coord<T>]) -> T {
        let directed = |from: &[Coord<T>], to: &[Coord<T>]| {
            from.iter()
                .map(|c| {
                    to.iter()
                        .map(|c2| Euclidean.distance(*c, *c2))
                        .fold(<T as Bounded>::max_value(), |accum, val| accum.min(val))
                })
                .fold(<T as Bounded>::min_value(), |accum, val| accum.max(val))
        };
        directed(a, b).max(directed(b, a))
    }

    fn check_random_coords<T: GeoFloat>(values: &[T]) {
        let mut rng = rand_pcg::Pcg32::seed_from_u64(42);
        for _ in 0..10_000 {
            let mut random_coords = || -> Vec<Coord<T>> {
                (0..rng.random_range(0..8))
                    .map(|_| Coord {
                        x: values[rng.random_range(0..values.len())],
                        y: values[rng.random_range(0..values.len())],
                    })
                    .collect()
            };
            let (a, b) = (random_coords(), random_coords());
            assert_eq!(
                LineString::new(a.clone()).hausdorff_distance(&LineString::new(b.clone())),
                exhaustive_hausdorff_distance(&a, &b),
                "{a:?} {b:?}"
            );
        }
    }

    #[test]
    fn matches_exhaustive_search_with_ties() {
        check_random_coords::<f64>(&[0., 1., 2., 3., 4., 5.]);
        check_random_coords::<f32>(&[0., 1., 2., 3., 4., 5.]);
    }

    #[test]
    fn matches_exhaustive_search_with_extreme_values() {
        check_random_coords(&[
            0.,
            -0.,
            0.1,
            -3.5,
            1e-170,
            3e-170,
            1e200,
            f64::MAX,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
        ]);
        check_random_coords(&[
            0.,
            -0.,
            0.1,
            -3.5,
            1e-25,
            3e-25,
            1e30,
            f32::MAX,
            f32::INFINITY,
            f32::NEG_INFINITY,
            f32::NAN,
        ]);
    }

    #[test]
    fn matches_exhaustive_search_on_outlines() {
        fn check<T: GeoFloat>(a: LineString<T>, mut b: LineString<T>) {
            let expected = exhaustive_hausdorff_distance(&a.0, &b.0);
            assert_eq!(a.hausdorff_distance(&b), expected);
            assert_eq!(b.hausdorff_distance(&a), expected);
            b.0.reverse();
            assert_eq!(a.hausdorff_distance(&b), expected);
            b.0.rotate_left(100);
            assert_eq!(a.hausdorff_distance(&b), expected);
        }
        check::<f64>(
            geo_test_fixtures::vw_orig(),
            geo_test_fixtures::vw_simplified(),
        );
        check::<f32>(
            geo_test_fixtures::vw_orig(),
            geo_test_fixtures::vw_simplified(),
        );
    }

    #[test]
    fn empty_geometries() {
        let empty = MultiPoint::<f64>::empty();
        let point = Point::new(1., 2.);
        assert_eq!(empty.hausdorff_distance(&empty), f64::MIN);
        assert_eq!(empty.hausdorff_distance(&point), f64::MAX);
        assert_eq!(point.hausdorff_distance(&empty), f64::MAX);
    }
}

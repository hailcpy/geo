use criterion::{criterion_group, criterion_main};
use geo::{HausdorffDistance, LineString, MultiPoint, Point, Translate};
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};

fn criterion_benchmark(c: &mut criterion::Criterion) {
    c.bench_function("hausdorff distance f32", |bencher| {
        let ls_a = geo_test_fixtures::vw_orig::<f32>();
        let ls_b = geo_test_fixtures::vw_simplified::<f32>();

        bencher.iter(|| {
            criterion::black_box(
                criterion::black_box(&ls_a).hausdorff_distance(criterion::black_box(&ls_b)),
            );
        });
    });

    c.bench_function("hausdorff distance f64", |bencher| {
        let ls_a = geo_test_fixtures::vw_orig::<f64>();
        let ls_b = geo_test_fixtures::vw_simplified::<f64>();

        bencher.iter(|| {
            criterion::black_box(
                criterion::black_box(&ls_a).hausdorff_distance(criterion::black_box(&ls_b)),
            );
        });
    });

    c.bench_function("hausdorff distance opposite winding", |bencher| {
        let norway = geo_test_fixtures::norway_main::<f64>();
        let mut reversed = norway.translate(0.01, 0.01);
        reversed.0.reverse();

        bencher.iter(|| {
            criterion::black_box(
                criterion::black_box(&norway).hausdorff_distance(criterion::black_box(&reversed)),
            );
        });
    });

    c.bench_function("hausdorff distance random points", |bencher| {
        let mut rng = StdRng::seed_from_u64(42);
        let mut random_points = || -> MultiPoint {
            (0..1_000)
                .map(|_| Point::new(rng.random(), rng.random()))
                .collect()
        };
        let (points_a, points_b) = (random_points(), random_points());

        bencher.iter(|| {
            criterion::black_box(
                criterion::black_box(&points_a).hausdorff_distance(criterion::black_box(&points_b)),
            );
        });
    });

    c.bench_function("hausdorff distance worst case", |bencher| {
        // Every coord is farther from the other line than the one before, so no search stops early
        let ls_a: LineString = (0..1_000).map(|i| (0., i as f64)).collect();
        let ls_b: LineString = (0..1_000).map(|i| (1e6 + i as f64, 0.)).collect();

        bencher.iter(|| {
            criterion::black_box(
                criterion::black_box(&ls_a).hausdorff_distance(criterion::black_box(&ls_b)),
            );
        });
    });
}

criterion_group!(benches, criterion_benchmark);
criterion_main!(benches);

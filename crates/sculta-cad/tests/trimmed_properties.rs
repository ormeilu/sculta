use sculta_cad::AnalyticSolid;
use sculta_core::{math::Vec3, primitives::make_box, Scene};
use sculta_lang::pipeline::eval_pipe;
use std::f64::consts::PI;

#[test]
fn rotated_plate_is_not_its_bounding_box() {
    for angle in [0., 35.] {
        let mut mesh = make_box(40., 30., 6., 1);
        mesh.rotate_deg(0., 0., angle);
        let plate = AnalyticSolid::from_mesh(mesh)
            .expect("plate")
            .cut_cylinder(Vec3::ZERO, Vec3::Z, 3., 10., 32)
            .expect("bore");
        let volume = plate.exact_volume().expect("volume");
        assert!(
            (volume - (7200. - 54. * PI)).abs() < 1e-6,
            "{angle} degrees, volume {volume}"
        );
    }
}

#[test]
fn hole_caps_use_the_circle_not_the_inscribed_polygon() {
    for n in [24, 64] {
        let plate = AnalyticSolid::box_solid(40., 30., 6.)
            .expect("plate")
            .cut_cylinder(Vec3::ZERO, Vec3::Z, 3., 10., n)
            .expect("hole");
        assert!(
            (plate.exact_area() - (3240. + 18. * PI)).abs() < 1e-6,
            "area {}",
            plate.exact_area()
        );
    }
}

#[test]
fn shallow_flat_preserves_only_the_remaining_arc() {
    for n in [32, 128] {
        for angle in [0., 5.625] {
            let mut scene = Scene::new();
            eval_pipe(&mut scene,&format!("shaft = cyl(10,8,segs={n}) | rot(0,0,{angle}) | cut(box(2,8,12,at=(10.97,0,0)))")).expect("shaft");
            let shaft =
                AnalyticSolid::from_mesh((**scene.get_part("shaft").expect("shaft")).clone())
                    .expect("solid");
            let theta = (9.97_f64 / 10.).acos();
            let cap = 100. * (PI - theta + theta.sin() * theta.cos());
            assert!((shaft.exact_volume().expect("volume") - 8. * cap).abs() < 1e-6);
            assert!(
                (shaft.exact_area() - (2. * cap + 160. * (PI - theta + theta.sin()))).abs() < 1e-6
            );
        }
    }
}

#[test]
fn ring_edges_are_shared_in_opposite_directions() {
    let ring = AnalyticSolid::cylinder(16., 8., 32)
        .expect("stock")
        .cut_cylinder(Vec3::ZERO, Vec3::Z, 10., 12., 32)
        .expect("bore");
    let b = ring.boundary().expect("boundary");
    assert_eq!(b.edges().len(), 4);
    assert_eq!(b.faces().len(), 4);
    for id in b.edges().keys() {
        let uses: Vec<_> = b
            .faces()
            .values()
            .flat_map(|f| f.loops.iter().flatten())
            .filter(|(edge, _)| edge == id)
            .map(|(_, sense)| *sense)
            .collect();
        assert_eq!(uses.len(), 2);
        assert_ne!(uses[0], uses[1]);
    }
    assert!(b.faces().values().all(|face| face.adjacent.len() == 2));
    assert_eq!(
        b.bounds(),
        (Vec3::new(-16., -16., -4.), Vec3::new(16., 16., 4.))
    );
}

#[test]
fn unsupported_trim_does_not_invent_a_volume() {
    let mut m = sculta_core::primitives::make_cylinder(10., 8., 32, 1);
    m.rotate_deg(35., 0., 0.);
    let part = AnalyticSolid::from_mesh(m).expect("tilted cylinder");
    assert!(part.exact_volume().is_none());
    assert!(part.audit_consistency().measurement_error.is_some());
}

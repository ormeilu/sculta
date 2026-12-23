use sculta_cad::{resolve_face_reference, FaceReference, ReferenceStatus};
use sculta_core::{math::Vec3, primitives::make_extrude_2d, Scene};

#[test]
fn concave_pad_origin_is_independent_of_first_vertex() {
    // 6 x 4 stock with the upper-right 4 x 3 corner removed.
    let mut profile = [(0., 0.), (6., 0.), (6., 1.), (2., 1.), (2., 4.), (0., 4.)];
    let reference = FaceReference {
        id: "port".into(),
        part: "pad".into(),
        face_tag: Some("top".into()),
        expected_normal: None,
        normal_tol_deg: 5.,
        anchor_hint: None,
        edge_axis_hint: Some([1., 0., 0.]),
        dependent_features: vec!["bore".into()],
    };
    for angle in [20., 35.] {
        for _ in 0..profile.len() {
            profile.rotate_left(1);
            let mut pad = make_extrude_2d(&profile, 0., 6., 1).expect("pad");
            pad.rotate_deg(angle, 0., 0.);
            let mut scene = Scene::new();
            scene.set_part("pad", pad).expect("part");
            let ReferenceStatus::Resolved { workplane: wp } =
                resolve_face_reference(&scene, &reference)
            else {
                panic!("missing workplane")
            };
            assert!((wp.area - 12.).abs() < 1e-8, "area {}", wp.area);
            let port = wp.local_to_world(-1., 0.5, 0.);
            let expected = Vec3::new(1., 2., 6.).rotate_euler_xyz_deg(angle, 0., 0.);
            assert!((port - expected).len() < 1e-8, "port {port:?}");
        }
    }
}

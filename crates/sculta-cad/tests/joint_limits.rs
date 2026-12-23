use sculta_cad::{evaluate_joint_motion, place_by_joint, JointFrame, JointKind, JointSpec};
use sculta_core::{math::Vec3, primitives::make_box};

fn slider() -> JointSpec {
    let frame = |name: &str| JointFrame {
        name: name.into(),
        part: name.into(),
        origin: [0.; 3],
        axis: [0., 0., 1.],
        ref_dir: [1., 0., 0.],
    };
    JointSpec {
        name: "rail".into(),
        host: frame("rail"),
        child: frame("carriage"),
        kind: JointKind::Slider {
            min_dist: 0.,
            max_dist: 4.,
        },
    }
}

#[test]
fn bearing_contact_must_not_hide_penetration() {
    let joint = slider();
    let part = make_box(2., 2., 2., 1);
    let mut rail = make_box(3., 3., 1., 2);
    rail.translate(Vec3::new(0., 0., 1.5));
    let sweep = |end| {
        evaluate_joint_motion(
            &part,
            &joint,
            &[("rail".into(), &rail)],
            0.,
            end,
            4,
            0.1,
            &["rail".into()],
        )
        .expect("sweep")
    };
    assert!(sweep(0.).clear);
    let hit = sweep(2.);
    assert!(!hit.clear);
    assert!(hit.bearing_contacts_ignored.is_empty());
    assert_eq!(hit.first_failing_value, Some(0.5));
    assert_eq!(hit.colliding_obstacle.as_deref(), Some("rail"));
}

#[test]
fn placement_and_sweep_agree_on_limits() {
    let mut joint = slider();
    let part = make_box(1., 1., 1., 1);
    for kind in [
        JointKind::Rigid,
        JointKind::Slider {
            min_dist: 0.,
            max_dist: 4.,
        },
        JointKind::Revolute {
            min_deg: 0.,
            max_deg: 110.,
        },
    ] {
        joint.kind = kind;
        assert!(place_by_joint(&part, &joint.host, &joint.child, &joint.kind, 120.).is_err());
        let report =
            evaluate_joint_motion(&part, &joint, &[], 0., 120., 4, 0., &[]).expect("limit report");
        assert!(report.limit_exceeded);
        assert_eq!(report.steps_evaluated, 0);
    }
    joint.host.origin[0] = f64::NAN;
    assert!(place_by_joint(&part, &joint.host, &joint.child, &joint.kind, 0.).is_err());
}

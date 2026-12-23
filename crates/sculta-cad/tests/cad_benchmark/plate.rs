//! Shared before/after assertions run on the reopened deliverable.
use sculta_cad::{import_step_bytes, AnalyticSolid, SketchEntity, SketchSolveResult};
use sculta_core::{
    export::export_mesh_bytes_with_unit, features::extract_features, import::import_mesh_bytes,
    math::Vec3, MeshInvariants, PolyMesh, Unit,
};
use serde::Deserialize;
use serde_json::{json, Value};

#[derive(Deserialize)]
pub struct Fixture {
    units: String,
    tolerance: f64,
    pub before: Revision,
    pub after: Revision,
    pub unchanged: Dimensions,
}

#[derive(Deserialize)]
pub struct Revision {
    pub width: f64,
    hole_x: [f64; 2],
}

#[derive(Deserialize)]
pub struct Dimensions {
    pub depth: f64,
    thickness: f64,
    hole_y: f64,
    pub diameter: f64,
    pub end_offset: f64,
    centre: [f64; 3],
    axis: [f64; 3],
}

pub fn fixture() -> Fixture {
    serde_json::from_str(include_str!("plate.json")).expect("plate fixture")
}

impl Fixture {
    fn build(&self, solved: &SketchSolveResult, segments: usize) -> AnalyticSolid {
        let d = &self.unchanged;
        let (w, h, cx, cy) = solved
            .entities
            .iter()
            .find_map(|e| match e {
                SketchEntity::Rect {
                    id, w, h, cx, cy, ..
                } if id == "plate" => Some((*w, *h, *cx, *cy)),
                _ => None,
            })
            .expect("solved plate outline");
        let mut mesh = sculta_core::primitives::make_box(w, h, d.thickness, 1);
        mesh.translate(Vec3::new(cx, cy, 0.));
        let mut solid = AnalyticSolid::from_mesh(mesh).expect("stock");
        for entity in &solved.entities {
            if let SketchEntity::Circle { x, y, r, .. } = entity {
                solid = solid
                    .cut_cylinder(
                        Vec3::new(*x, *y, 0.),
                        Vec3::Z,
                        *r,
                        d.thickness + 2.,
                        segments,
                    )
                    .expect("cut solved circle");
            }
        }
        solid
    }

    fn check(&self, mesh: &PolyMesh, revision: &Revision) -> Result<(), Value> {
        let inv = MeshInvariants::compute(mesh);
        let d = &self.unchanged;
        if !inv.is_valid_solid() || inv.components != 1 || inv.genus != 2 {
            return Err(
                json!({"feature":"topology","expected":"one valid solid with two through holes","components":inv.components,"genus":inv.genus}),
            );
        }
        let check = |feature: &str, measured: f64, expected: f64| {
            if (measured - expected).abs() <= self.tolerance {
                Ok(())
            } else {
                Err(
                    json!({"feature":feature,"expected":expected,"measured":measured,"units":self.units}),
                )
            }
        };
        for (i, size) in [revision.width, d.depth, d.thickness]
            .into_iter()
            .enumerate()
        {
            check("size", inv.size[i], size)?;
            check(
                "centre",
                (inv.bbox_min[i] + inv.bbox_max[i]) / 2.,
                d.centre[i],
            )?;
        }
        let mut holes: Vec<_> = extract_features(mesh)
            .cylinders
            .into_iter()
            .filter(|c| c.kind == "bore")
            .collect();
        if holes.len() != 2 {
            return Err(json!({"feature":"bores","expected":2,"measured":holes.len()}));
        }
        holes.sort_by(|a, b| a.center[0].total_cmp(&b.center[0]));
        for (h, x) in holes.iter().zip(revision.hole_x) {
            check("hole_x", h.center[0], x)?;
            check(
                "end_offset",
                revision.width / 2. - h.center[0].abs(),
                d.end_offset,
            )?;
            check("hole_y", h.center[1], d.hole_y)?;
            check("diameter", h.diameter, d.diameter)?;
            check("height", h.height, d.thickness)?;
            if Vec3::from_array(h.axis).dot(Vec3::from_array(d.axis)).abs() < 1. - 1e-8 {
                return Err(json!({"feature":"axis","expected":d.axis,"measured":h.axis}));
            }
        }
        Ok(())
    }

    pub fn exercise(&self, before: &SketchSolveResult, after: &SketchSolveResult) -> Value {
        let mut reports = Vec::new();
        for (name, solved, expected) in [
            ("before", before, &self.before),
            ("after", after, &self.after),
        ] {
            for segments in [32, 64] {
                let part = self.build(solved, segments);
                for format in ["step", "stl", "3mf"] {
                    let mesh = if format == "step" {
                        let bytes = part.export_step_strict(Unit::Millimeter).expect("STEP");
                        let imported = import_step_bytes(&bytes).expect("read STEP");
                        assert!(imported.is_watertight());
                        assert_eq!(imported.summary.unit, self.units);
                        assert_eq!(imported.summary.solids.len(), 1);
                        imported.scene.merged_scene_mesh().expect("STEP mesh")
                    } else {
                        let bytes =
                            export_mesh_bytes_with_unit(part.mesh(), format, Unit::Millimeter)
                                .expect("export mesh");
                        import_mesh_bytes(&bytes, format).expect("read exported mesh")
                    };
                    let report = json!({"revision":name,"format":format,"segments":segments,"failure":self.check(&mesh,expected).err()});
                    assert!(report["failure"].is_null(), "{report}");
                    reports.push(report);
                }
            }
        }
        json!(reports)
    }
}

#[test]
fn rejects_stale_hole_centres_even_if_width_and_hole_count_pass() {
    let f = fixture();
    let mut stale =
        AnalyticSolid::box_solid(f.after.width, f.unchanged.depth, f.unchanged.thickness)
            .expect("plate");
    for x in f.before.hole_x {
        stale = stale
            .cut_cylinder(Vec3::new(x, 0., 0.), Vec3::Z, 2., 10., 32)
            .expect("hole");
    }
    let bytes = export_mesh_bytes_with_unit(stale.mesh(), "stl", Unit::Millimeter).expect("STL");
    let mesh = import_mesh_bytes(&bytes, "stl").expect("read STL");
    let failure = f.check(&mesh, &f.after).expect_err("old pattern");
    assert_eq!(failure["feature"], "hole_x");
}

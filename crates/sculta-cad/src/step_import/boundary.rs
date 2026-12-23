//! Opt-in queries on the actual STEP graph emitted by Sculta. Scope: planes
//! and axial cylinder bands bounded by horizontal circles/arcs and generators.
use super::{parse_ref, split_top_level, ParsedStep};
use sculta_core::{
    analytic::AnalyticSurface,
    export::write_step_bytes_with_unit,
    invariants::MeshInvariants,
    math::{Aabb, Vec3},
    PolyMesh, Unit,
};
use serde::Serialize;
use std::{
    collections::{BTreeMap, BTreeSet},
    f64::consts::TAU,
};

/// STEP entity IDs are scoped to this revision.
#[derive(Debug, Clone, Serialize)]
pub struct TrimFace {
    pub surface: AnalyticSurface,
    pub same_sense: bool,
    pub loops: Vec<Vec<(usize, bool)>>,
    pub adjacent: BTreeSet<usize>,
    pub area: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct Edge {
    pub start: Vec3,
    pub end: Vec3,
    pub arc: Option<Arc>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Arc {
    pub center: Vec3,
    pub radius: f64,
    /// Signed sweep in XY, including full circles.
    pub radians: f64,
}

/// Validated bounded faces and oriented edge loops in model coordinates.
/// IDs refer to one lift. Geometry is independent of the STEP unit declaration.
#[derive(Debug, Clone, Serialize)]
pub struct Boundary {
    tolerance: f64,
    volume: f64,
    area: f64,
    min: Vec3,
    max: Vec3,
    faces: BTreeMap<usize, TrimFace>,
    edges: BTreeMap<usize, Edge>,
}

impl Boundary {
    pub(crate) fn lift(mesh: &PolyMesh) -> Result<Self, String> {
        if !MeshInvariants::compute(mesh).is_valid_solid() {
            return Err("invalid mesh".into());
        }
        // The STEP writer owns trimming and intersection snapping. Use the same
        // result for queries so a partial cylinder cannot become a full band.
        let bytes = write_step_bytes_with_unit(mesh, Unit::Millimeter)?;
        let doc = ParsedStep::parse(std::str::from_utf8(&bytes).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
        let mut solid = Self {
            tolerance: 1e-7 * mesh.aabb().size().len().max(1.),
            volume: 0.,
            area: 0.,
            min: Vec3::ZERO,
            max: Vec3::ZERO,
            faces: BTreeMap::new(),
            edges: BTreeMap::new(),
        };
        solid.measure(&doc, mesh.aabb().center())?;
        let mut seen = BTreeSet::new();
        for sr in mesh.faces.iter().filter_map(|f| f.surface) {
            let src = &mesh.surfaces[sr.id as usize];
            if matches!(src, AnalyticSurface::Cylinder { .. })
                && seen.insert((sr.id, sr.same_sense))
                && !solid.faces.values().any(|f| {
                    src.same_oriented_quadric(
                        sr.same_sense,
                        &f.surface,
                        f.same_sense,
                        solid.tolerance,
                    )
                })
            {
                return Err(format!(
                    "cylinder {} was lost or faceted during export",
                    sr.id
                ));
            }
        }
        Ok(solid)
    }

    pub fn area_on(&self, src: &AnalyticSurface, sense: bool) -> Option<f64> {
        self.faces
            .values()
            .filter(|f| {
                src.same_oriented_plane(sense, &f.surface, f.same_sense, self.tolerance)
                    || src.same_oriented_quadric(sense, &f.surface, f.same_sense, self.tolerance)
            })
            .map(|f| f.area)
            .reduce(|a, b| a + b)
    }

    pub fn volume(&self) -> f64 {
        self.volume
    }
    pub fn area(&self) -> f64 {
        self.area
    }
    pub fn bounds(&self) -> (Vec3, Vec3) {
        (self.min, self.max)
    }
    pub fn faces(&self) -> &BTreeMap<usize, TrimFace> {
        &self.faces
    }
    pub fn edges(&self) -> &BTreeMap<usize, Edge> {
        &self.edges
    }

    fn measure(&mut self, doc: &ParsedStep, reference: Vec3) -> Result<(), String> {
        let mut uses: BTreeMap<usize, Vec<(usize, bool)>> = BTreeMap::new();
        let mut bounds = Aabb::empty();

        let mut flux = 0.;
        let mut planes = false;
        for fid in doc.single_shell_faces()? {
            let (rings, sid, sense) = doc
                .parse_advanced_face(fid)
                .ok_or_else(|| format!("unsupported face #{fid}"))?;
            let surface = doc
                .parse_analytic_surface(sid)
                .ok_or_else(|| format!("unknown surface #{sid}"))?;
            let mut loops = Vec::new();
            let mut vector_area = Vec3::ZERO;
            let mut rims = Vec::new();
            for (bound, _) in rings {
                let ring = doc.bound_edges(bound);
                let mut vertices = Vec::new();
                for &(id, forward) in &ring {
                    let (a, b, curve, same) = doc
                        .parse_edge_curve(id)
                        .ok_or_else(|| format!("bad edge #{id}"))?;
                    vertices.push(if forward { (a, b) } else { (b, a) });
                    uses.entry(id).or_default().push((fid, forward));
                    if let std::collections::btree_map::Entry::Vacant(slot) = self.edges.entry(id) {
                        let edge = doc
                            .trim_edge(a, b, curve, same, self.tolerance)
                            .map_err(|e| format!("edge #{id}: {e}"))?;
                        edge.extend(&mut bounds);
                        slot.insert(edge);
                    }
                    let e = &self.edges[&id];
                    let sign = if forward { 1. } else { -1. };
                    if !e.on(surface, self.tolerance) {
                        return Err(format!("edge #{id} off face #{fid}"));
                    }
                    vector_area += (e.start - reference).cross(e.end - reference) * (0.5 * sign);
                    if let Some(arc) = &e.arc {
                        // Replace the chord's area with the oriented circular segment.
                        let t = sign * arc.radians;
                        vector_area += Vec3::Z * (0.5 * arc.radius.powi(2) * (t - t.sin()));
                        rims.push((arc.center.z, t));
                    }
                }
                if vertices.is_empty()
                    || vertices
                        .iter()
                        .zip(vertices.iter().cycle().skip(1))
                        .any(|(a, b)| a.1 != b.0)
                {
                    return Err(format!("open loop #{bound}"));
                }
                loops.push(ring);
            }
            // Divergence theorem using F=(0,0,z-z_ref). Vertical walls have zero flux.
            let area = match surface {
                AnalyticSurface::Plane { origin, normal, .. } => {
                    let outward = if sense { normal } else { -normal };
                    if normal.z.abs() > 1e-9 && (1. - normal.z.abs()).abs() > 1e-12 {
                        return Err(format!("face #{fid}: inclined plane unsupported"));
                    }
                    let area = vector_area.dot(outward);
                    flux += area * outward.z;
                    self.volume += area * outward.z * (origin.z - reference.z);
                    planes = true;
                    area
                }
                AnalyticSurface::Cylinder { axis, radius, .. }
                    if axis.cross(Vec3::Z).len() < 1e-9 =>
                {
                    let [(a, u), (b, v)] = rims.as_slice() else {
                        return Err(format!("face #{fid}: expected two circular rims"));
                    };
                    if (u + v).abs() * radius > self.tolerance {
                        return Err(format!("face #{fid}: mismatched rims"));
                    }
                    radius * u.abs() * (a - b).abs()
                }
                _ => return Err(format!("unsupported surface #{sid}")),
            };
            if !area.is_finite() || area <= 0. {
                return Err(format!("invalid orientation or area on face #{fid}"));
            }
            self.area += area;
            self.faces.insert(
                fid,
                TrimFace {
                    surface,
                    same_sense: sense,
                    loops,
                    area,
                    adjacent: BTreeSet::new(),
                },
            );
        }
        for (id, pair) in uses {
            let [(a, u), (b, v)] = pair.as_slice() else {
                return Err(format!("unpaired edge #{id}"));
            };
            if a == b || u == v {
                return Err(format!("inconsistent edge #{id}"));
            }
            self.faces
                .get_mut(a)
                .expect("recorded face")
                .adjacent
                .insert(*b);
            self.faces
                .get_mut(b)
                .expect("recorded face")
                .adjacent
                .insert(*a);
        }
        if !planes
            || !bounds.is_valid()
            || !self.volume.is_finite()
            || self.volume <= 0.
            || flux.abs() > 1e-7 * self.area
        {
            return Err("unbalanced shell".into());
        }
        self.min = bounds.min;
        self.max = bounds.max;
        Ok(())
    }
}

impl ParsedStep {
    fn single_shell_faces(&self) -> Result<Vec<usize>, String> {
        let shells: Vec<_> = self
            .entities
            .iter()
            .filter(|(_, e)| e.kind == "CLOSED_SHELL")
            .map(|(id, _)| *id)
            .collect();
        let [shell] = shells.as_slice() else {
            return Err("expected one closed shell".into());
        };
        Ok(self.shell_faces(*shell))
    }
    fn trim_edge(
        &self,
        a: usize,
        b: usize,
        curve: usize,
        same: bool,
        tol: f64,
    ) -> Result<Edge, String> {
        let start = self.vertex_point(a).ok_or("missing start")?;
        let end = self.vertex_point(b).ok_or("missing end")?;
        let c = self.entities.get(&curve).ok_or("missing curve")?;
        let arc = match c.kind.as_str() {
            "LINE" if (start - end).len() > tol => None,
            "CIRCLE" => {
                let args = split_top_level(&c.args);
                let (center, axis, _) = args
                    .get(1)
                    .and_then(|v| parse_ref(v))
                    .and_then(|id| self.axis2(id))
                    .ok_or("circle axis")?;
                let radius = args
                    .get(2)
                    .and_then(|v| v.parse::<f64>().ok())
                    .ok_or("circle radius")?;
                let u = start - center;
                let v = end - center;
                if axis.cross(Vec3::Z).len() > 1e-9
                    || radius <= tol
                    || [u, v]
                        .iter()
                        .any(|d| d.z.abs() > tol || (d.len() - radius).abs() > tol)
                {
                    return Err("not a horizontal circular arc".into());
                }
                let sign = if same {
                    axis.z.signum()
                } else {
                    -axis.z.signum()
                };
                let radians = sign
                    * if a == b {
                        TAU
                    } else {
                        (sign * u.cross(v).z).atan2(u.dot(v)).rem_euclid(TAU)
                    };
                Some(Arc {
                    center,
                    radius,
                    radians,
                })
            }
            other => return Err(format!("unsupported or degenerate {other}")),
        };
        Ok(Edge { start, end, arc })
    }
}
impl Edge {
    fn on(&self, surface: AnalyticSurface, tol: f64) -> bool {
        if [self.start, self.end]
            .iter()
            .any(|p| surface.signed_distance(*p).abs() > tol)
        {
            return false;
        }
        match (surface, &self.arc) {
            (AnalyticSurface::Plane { normal, .. }, Some(_)) => normal.cross(Vec3::Z).len() < 1e-9,
            (AnalyticSurface::Plane { .. }, None) => true,
            (
                AnalyticSurface::Cylinder {
                    origin,
                    axis,
                    radius,
                    ..
                },
                Some(a),
            ) => (a.center - origin).cross(axis).len() <= tol && (radius - a.radius).abs() <= tol,
            (AnalyticSurface::Cylinder { axis, .. }, None) => {
                (self.start - self.end).cross(axis).len() <= tol
            }
            _ => false,
        }
    }

    fn extend(&self, bounds: &mut Aabb) {
        bounds.include(self.start);
        bounds.include(self.end);
        if let Some(arc) = &self.arc {
            let u = self.start - arc.center;
            for d in [Vec3::X, Vec3::Y, -Vec3::X, -Vec3::Y] {
                let t = (arc.radians.signum() * u.cross(d).z)
                    .atan2(u.dot(d))
                    .rem_euclid(TAU);
                if t <= arc.radians.abs() {
                    bounds.include(arc.center + d * arc.radius);
                }
            }
        }
    }
}

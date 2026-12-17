//! Camera bases, assembly bounds, and orthographic fitting.

use metis_platform::Rect;

use super::{FacetMesh, Millimetre, Point3, RenderError, is_copper};

#[derive(Clone, Copy)]
/// Pixel rectangle reserving labels around a geometry viewport.
pub struct Panel {
    /// Left surface coordinate.
    pub x: i32,
    /// Top surface coordinate.
    pub y: i32,
    /// Horizontal extent in pixels.
    pub width: i32,
    /// Vertical extent in pixels.
    pub height: i32,
}

impl Panel {
    /// Constructs a panel rectangle.
    #[must_use]
    pub const fn new(x: i32, y: i32, width: i32, height: i32) -> Self {
        Self {
            x,
            y,
            width,
            height,
        }
    }

    /// Full labelled panel area.
    #[must_use]
    pub const fn rect(self) -> Rect {
        Rect::new(self.x, self.y, self.width, self.height)
    }

    /// Inset area reserved for projected facets.
    #[must_use]
    pub const fn viewport(self) -> Rect {
        Rect::new(self.x + 30, self.y + 50, self.width - 60, self.height - 105)
    }
}

#[derive(Clone, Copy)]
struct Vec3 {
    x: f64,
    y: f64,
    z: f64,
}

impl Vec3 {
    fn dot(self, point: Point3) -> f64 {
        let x = point.x.millimetres();
        let y = point.y.millimetres();
        let z = point.z.millimetres();
        self.x.mul_add(x, self.y.mul_add(y, self.z * z))
    }

    fn normalized(self) -> Self {
        let length = self
            .x
            .mul_add(self.x, self.y.mul_add(self.y, self.z * self.z))
            .sqrt();
        Self {
            x: self.x / length,
            y: self.y / length,
            z: self.z / length,
        }
    }
}

#[derive(Clone, Copy)]
/// Orthographic view basis in source assembly coordinates.
pub struct Camera {
    right: Vec3,
    up: Vec3,
    toward_camera: Vec3,
}

impl Camera {
    /// Positive-Z view preserving X to the right and Y upward.
    pub const TOP: Self = Self {
        right: Vec3 {
            x: 1.0,
            y: 0.0,
            z: 0.0,
        },
        up: Vec3 {
            x: 0.0,
            y: 1.0,
            z: 0.0,
        },
        toward_camera: Vec3 {
            x: 0.0,
            y: 0.0,
            z: 1.0,
        },
    };

    /// Equal-axis oblique view with positive Z upward and toward the camera.
    #[must_use]
    pub fn oblique() -> Self {
        Self {
            right: Vec3 {
                x: 1.0,
                y: 1.0,
                z: 0.0,
            }
            .normalized(),
            up: Vec3 {
                x: -1.0,
                y: 1.0,
                z: 2.0,
            }
            .normalized(),
            toward_camera: Vec3 {
                x: 1.0,
                y: -1.0,
                z: 1.0,
            }
            .normalized(),
        }
    }
}

#[derive(Clone, Copy)]
/// Source-coordinate bounds of every assembly facet.
pub struct Bounds3 {
    min: Point3,
    max: Point3,
}

impl Bounds3 {
    /// Finds finite bounds around a nonempty mesh.
    ///
    /// # Errors
    ///
    /// Rejects an empty mesh or non-finite coordinates.
    pub fn from_mesh(mesh: &FacetMesh) -> Result<Self, RenderError> {
        let mut min = Point3 {
            x: Millimetre::from_millimetres(f64::INFINITY),
            y: Millimetre::from_millimetres(f64::INFINITY),
            z: Millimetre::from_millimetres(f64::INFINITY),
        };
        let mut max = Point3 {
            x: Millimetre::from_millimetres(f64::NEG_INFINITY),
            y: Millimetre::from_millimetres(f64::NEG_INFINITY),
            z: Millimetre::from_millimetres(f64::NEG_INFINITY),
        };
        let mut any = false;
        for point in mesh
            .bodies
            .iter()
            .flat_map(|body| body.triangles.iter())
            .flat_map(|triangle| triangle.vertices)
        {
            if !point.x.is_finite() || !point.y.is_finite() || !point.z.is_finite() {
                return Err(RenderError::InvalidMesh);
            }
            any = true;
            min.x = min.x.min(point.x);
            min.y = min.y.min(point.y);
            min.z = min.z.min(point.z);
            max.x = max.x.max(point.x);
            max.y = max.y.max(point.y);
            max.z = max.z.max(point.z);
        }
        any.then_some(Self { min, max })
            .ok_or(RenderError::EmptyMesh)
    }

    fn center(self) -> Point3 {
        Point3 {
            x: (self.min.x + self.max.x) * 0.5,
            y: (self.min.y + self.max.y) * 0.5,
            z: (self.min.z + self.max.z) * 0.5,
        }
    }

    /// X, Y, and Z span in source millimetres.
    #[must_use]
    pub fn extent(self) -> Point3 {
        Point3 {
            x: self.max.x - self.min.x,
            y: self.max.y - self.min.y,
            z: self.max.z - self.min.z,
        }
    }
}

#[derive(Clone, Copy)]
/// One facet vertex in framebuffer and camera-depth coordinates.
pub struct Projected {
    /// Horizontal framebuffer coordinate.
    pub x: f64,
    /// Vertical framebuffer coordinate.
    pub y: f64,
    /// Camera-space depth; larger values are nearer.
    pub depth: f64,
}

/// Fitted orthographic transformation for one mesh viewport.
pub struct Projection {
    camera: Camera,
    center: Point3,
    scale: f64,
    screen_x: f64,
    screen_y: f64,
}

impl Projection {
    /// Fits selected bodies into a viewport without changing axis scale.
    ///
    /// # Errors
    ///
    /// Rejects empty, non-finite, or collapsed selected geometry.
    pub fn fit(
        mesh: &FacetMesh,
        camera: Camera,
        viewport: Rect,
        filter: BodyFilter,
    ) -> Result<Self, RenderError> {
        let bounds = Bounds3::from_mesh(mesh)?;
        let center = bounds.center();
        let mut min_u = f64::INFINITY;
        let mut max_u = f64::NEG_INFINITY;
        let mut min_v = f64::INFINITY;
        let mut max_v = f64::NEG_INFINITY;
        for point in mesh
            .bodies
            .iter()
            .filter(|body| filter.includes(&body.name))
            .flat_map(|body| body.triangles.iter())
            .flat_map(|triangle| triangle.vertices)
        {
            let relative = Point3 {
                x: point.x - center.x,
                y: point.y - center.y,
                z: point.z - center.z,
            };
            let u = camera.right.dot(relative);
            let v = camera.up.dot(relative);
            min_u = min_u.min(u);
            max_u = max_u.max(u);
            min_v = min_v.min(v);
            max_v = max_v.max(v);
        }
        let width = max_u - min_u;
        let height = max_v - min_v;
        let available_width = f64::from(viewport.width) * 0.90;
        let available_height = f64::from(viewport.height) * 0.90;
        let scale = match (width > 0.0, height > 0.0) {
            (true, true) => (available_width / width).min(available_height / height),
            (true, false) => available_width / width,
            (false, true) => available_height / height,
            (false, false) => return Err(RenderError::InvalidMesh),
        };
        if !scale.is_finite() || scale <= 0.0 {
            return Err(RenderError::InvalidMesh);
        }
        Ok(Self {
            camera,
            center,
            scale,
            screen_x: f64::from(viewport.x) + f64::from(viewport.width) * 0.5
                - (min_u + max_u) * 0.5 * scale,
            screen_y: f64::from(viewport.y)
                + f64::from(viewport.height) * 0.5
                + (min_v + max_v) * 0.5 * scale,
        })
    }

    /// Projects a source millimetre coordinate into the fitted viewport.
    #[must_use]
    pub fn point(&self, point: Point3) -> Projected {
        let relative = Point3 {
            x: point.x - self.center.x,
            y: point.y - self.center.y,
            z: point.z - self.center.z,
        };
        Projected {
            x: self
                .camera
                .right
                .dot(relative)
                .mul_add(self.scale, self.screen_x),
            y: self
                .camera
                .up
                .dot(relative)
                .mul_add(-self.scale, self.screen_y),
            depth: self.camera.toward_camera.dot(relative),
        }
    }
}

#[derive(Clone, Copy)]
/// Body selection for one projection pane.
pub enum BodyFilter {
    /// Every assembly body.
    All,
    /// Bodies whose names begin with `copper_`.
    Copper,
}

impl BodyFilter {
    /// Tests whether one source body belongs in this view.
    #[must_use]
    pub fn includes(self, name: &str) -> bool {
        match self {
            Self::All => true,
            Self::Copper => is_copper(name),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{BodyFilter, Bounds3, Camera, Projection};
    use crate::mechanical::{FacetMesh, Millimetre, Point3};

    fn at(x: f64, y: f64, z: f64) -> Point3 {
        Point3 {
            x: Millimetre::from_millimetres(x),
            y: Millimetre::from_millimetres(y),
            z: Millimetre::from_millimetres(z),
        }
    }
    use metis_platform::Rect;

    #[test]
    fn top_projection_preserves_source_axis_direction_and_extents() {
        let mesh = FacetMesh::parse(
            "mesh mm 1\nbody board\ntri -1 -2 0 3 -2 0 3 2 0\ntri -1 -2 0 3 2 0 -1 2 0\nend",
        )
        .expect("invariant: projection fixture is a finite rectangle");
        let extent = Bounds3::from_mesh(&mesh)
            .expect("finite mesh bounds")
            .extent();
        assert_eq!(extent, at(4.0, 4.0, 0.0));
        let projection = Projection::fit(
            &mesh,
            Camera::TOP,
            Rect::new(0, 0, 100, 100),
            BodyFilter::All,
        )
        .expect("finite top projection");
        let lower_left = projection.point(at(-1.0, -2.0, 0.0));
        let upper_right = projection.point(at(3.0, 2.0, 0.0));
        assert!(lower_left.x < upper_right.x);
        assert!(lower_left.y > upper_right.y);
        assert_eq!((lower_left.depth, upper_right.depth), (0.0, 0.0));
    }
}

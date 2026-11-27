use crate::spectrum::check_length;
use crate::{Complex64, GridLayer, GridStack, Stack, TmmError};

/// One value for an entire wavelength grid, or one value per wavelength.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum GridValues<'a, T> {
    Constant(T),
    Samples(&'a [T]),
}

impl<T: Default> Default for GridValues<'_, T> {
    fn default() -> Self {
        Self::Constant(T::default())
    }
}

impl<'a, T: Copy> GridValues<'a, T> {
    pub(crate) fn check_length(self, what: &'static str, count: usize) -> Result<(), TmmError> {
        match self {
            Self::Constant(_) => Ok(()),
            Self::Samples(values) => check_length(what, count, values.len()),
        }
    }

    pub(crate) fn at(self, i: usize) -> T {
        match self {
            Self::Constant(value) => value,
            Self::Samples(values) => values[i],
        }
    }

    pub(crate) fn expand(self, what: &'static str, count: usize) -> Result<Vec<T>, TmmError> {
        self.check_length(what, count)?;
        Ok(match self {
            Self::Constant(value) => vec![value; count],
            Self::Samples(values) => values.to_vec(),
        })
    }

    pub(crate) fn all(self, test: impl FnMut(&T) -> bool) -> bool {
        match self {
            Self::Constant(value) => std::iter::once(&value).all(test),
            Self::Samples(values) => values.iter().all(test),
        }
    }
}

/// A stack over a wavelength grid. Each index may be constant or sampled.
/// Use `SpectralStack<Jet>` (with a lifetime as needed) for phase calculations.
pub type SpectralStack<'a, I = Complex64> = Stack<'a, GridValues<'a, I>>;

pub(crate) struct PowerGrid<'a> {
    pub stack: GridStack,
    pub angle: GridValues<'a, f64>,
}

impl<'a> PowerGrid<'a> {
    pub fn new(
        stack: &SpectralStack<'_>,
        count: usize,
        angle: GridValues<'a, f64>,
    ) -> Result<Self, TmmError> {
        angle.check_length("angles", count)?;
        let stack = GridStack {
            incident: stack.incident.expand("incident medium index", count)?,
            substrate: stack.substrate.expand("substrate index", count)?,
            layers: stack
                .layers
                .iter()
                .map(|layer| {
                    Ok(GridLayer {
                        index: layer.index.expand("layer index", count)?,
                        thickness_nm: layer.thickness_nm,
                    })
                })
                .collect::<Result<_, TmmError>>()?,
        };
        Ok(Self { stack, angle })
    }

    pub fn angles(&self) -> &[f64] {
        match &self.angle {
            GridValues::Constant(angle) => std::slice::from_ref(angle),
            GridValues::Samples(angles) => angles,
        }
    }
}

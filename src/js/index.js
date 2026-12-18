/**
 * tmmcore : transfer-matrix method for multilayer thin films.
 *
 * Two interchangeable implementations of the same physics:
 *
 *   • a JavaScript reference implementation, always available, no dependencies
 *   • a C kernel compiled to WebAssembly
 *
 * The JavaScript path works immediately on import. WebAssembly is opt-in: load
 * the `.wasm` bytes, instantiate, and call the same names on the instance.
 *
 * Each stack calculation takes a stack, a wavelength in nm or a list of them, and options
 * such as { angle, pol } (calls.js):
 *
 *   const stack = { incident: 1, substrate: 1.52,
 *                   layers: [{ n: 2.35, d: 58.5 }, { n: 1.46, d: 94.2 }] };
 *   rta(stack, 550).R                          R for natural light at 550 nm
 *   rtaSpectrum(stack, wavelengths, { angle: 45, pol: 's' }).R
 *   ellipsometry(stack, 550, { angle: 65 })   Ψ and Δ in degrees
 *
 * Conventions, which matter more than anything else here:
 *   ñ = n + ik              k ≥ 0 for absorbing media
 *   time factor exp(−iωt)
 *   wavelengths and thicknesses in nm, angles in degrees from normal
 *   complex numbers in the primitives and jets are [re, im] pairs
 *   layers are ordered from the incident medium toward the substrate
 *
 * MIT licensed.
 */

import { rtaKernel, rtaSpectrumKernel, prepareRtaSpectrumKernel, rtaSpectrumPolarizedKernel } from './rta.js';
import { ellipsometryKernels } from './ellipsometry.js';
import {
    tmmThicknessJacobian as jacobianKernel,
    tmmThicknessHessian as hessianKernel,
    tmmNeedleScan as needleKernel,
    jacobianSpectrumKernel, hessianSpectrumKernel, needleScanSpectrumKernel,
} from './derivatives.js';
import {
    tmmPhaseDispersion as phaseKernel,
    tmmPhaseThicknessJacobian as phaseJacobianKernel,
    phaseSpectrumKernel, phaseJacobianSpectrumKernel,
    coefficientJetsKernel, coefficientThicknessJetsKernel,
    coefficientPhaseDispersion as readCoefficientPhase,
    coefficientPhaseThicknessDerivatives as readCoefficientDerivatives,
} from './phase.js';
import { monitorCurveKernel, depositionSpectraKernel, growingStackKernel } from './growing.js';
import { coefficientsKernel, interfaceAdmittancesKernel, fieldProfileKernel } from './optics.js';
import { stackCalls } from './calls.js';
import { pointStack, gridStack, pairOf, pairsOver } from './stack.js';

export const {
    rta, rtaSpectrum, rtaMixed, rtaSpectrumMixed, rtaSpectrumPolarized,
    prepareRtaSpectrum, prepareRtaSpectrumMixed,
    ellipsometry, ellipsometrySpectrum, ellipsometryJacobian, ellipsometryJacobianSpectrum,
    jacobian, jacobianSpectrum,
    hessian, hessianSpectrum,
    needleScan, needleScanSpectrum,
    phase, phaseSpectrum,
    coefficients, interfaceAdmittances, fieldProfile,
    coefficientJets, coefficientThicknessJets,
    coefficientPhaseDispersion, coefficientPhaseThicknessDerivatives,
    phaseJacobian, phaseJacobianSpectrum,
    monitorCurve, depositionSpectra, growingStack,
} = stackCalls({
    pointStack,
    gridStack,
    rta: rtaKernel,
    ellipsometry: ellipsometryKernels,
    jacobian: (lambda, theta, pol, { n0, ns, layers }) => jacobianKernel(lambda, theta, pol, n0, ns, layers),
    hessian: (lambda, theta, pol, { n0, ns, layers }) => hessianKernel(lambda, theta, pol, n0, ns, layers),
    needleScan: (lambda, theta, pol, { n0, ns, layers }, { candidates, fractions }) =>
        needleKernel(lambda, theta, pol, n0, ns, layers, candidates.map(pairOf), fractions),
    phase: (lambda, theta, pol, { n0Jet, nsJet, layers }, sine) =>
        phaseKernel(lambda, theta, pol, n0Jet, nsJet, layers, { sinTheta0Jet: sine }),
    phaseJacobian: (lambda, theta, pol, { n0Jet, nsJet, layers }, sine) =>
        phaseJacobianKernel(lambda, theta, pol, n0Jet, nsJet, layers, { sinTheta0Jet: sine }),
    rtaSpectrum: rtaSpectrumKernel,
    prepareRtaSpectrum: prepareRtaSpectrumKernel,
    rtaSpectrumPolarized: rtaSpectrumPolarizedKernel,
    jacobianSpectrum: jacobianSpectrumKernel,
    hessianSpectrum: hessianSpectrumKernel,
    needleScanSpectrum: (grid, pol, { candidates, fractions }) => needleScanSpectrumKernel(grid, pol, {
        candNK: candidates.map(candidate => pairsOver(candidate, grid.lambdas.length)), fracs: fractions,
    }),
    coefficients: coefficientsKernel,
    interfaceAdmittances: interfaceAdmittancesKernel,
    fieldProfile: fieldProfileKernel,
    coefficientJets: coefficientJetsKernel,
    coefficientThicknessJets: coefficientThicknessJetsKernel,
    coefficientPhaseDispersion: readCoefficientPhase,
    coefficientPhaseThicknessDerivatives: readCoefficientDerivatives,
    phaseSpectrum: phaseSpectrumKernel,
    phaseJacobianSpectrum: phaseJacobianSpectrumKernel,
    monitorCurve: (lambda, theta, { n0, ns, layers }, { top, thicknesses }) =>
        monitorCurveKernel({ lambda_nm: lambda, theta_deg: theta, n0, ns, base: layers, top, thicknesses }),
    depositionSpectra: ({ layerNK, thick, ...grid }) =>
        depositionSpectraKernel({ ...grid, layerNK: [...layerNK].reverse(), thick: [...thick].reverse() }),
    growingStack: growingStackKernel,
});

// The original options-based entry points accept a caller-defined wavelength jet.
export { tmmCoefficientJets, tmmCoefficientThicknessJets } from './phase.js';

// Low-level primitives, for building variants on the same conventions
export {
    cadd, csub, cmul, cdiv, cabs2, cconj, csqrt, ccos, csin, creal, cimag,
    matmul, rescaleMatrix, snellCosTheta, incidentCosTheta, layerMatrix, layerLogScale, cmatvec,
} from './primitives.js';

// Unit helpers
export { C_NM_PER_FS, omegaFromLambdaNm } from './phase.js';

// Taylor-jet arithmetic. The phase calls take a dispersive index as a jet;
// these compose one from any dispersion formula you can write.
export * from './jet.js';

export * from '../wasm/index.js';

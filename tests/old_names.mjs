/** Public entry points after the 0.5 deprecation period. */
import assert from 'node:assert/strict';
import * as js from 'tmmcore';
import * as oldModule from 'tmmcore/tmm.js';
import * as oldPhase from 'tmmcore/phase.js';
import { loadKernel, pointJetStack, LAMBDAS } from './design.mjs';

const wasm = await loadKernel();
for (const name of [
    'tmm', 'tmmThicknessJacobian', 'tmmThicknessHessian', 'tmmNeedleScan',
    'tmmPhaseDispersion', 'tmmPhaseThicknessJacobian',
    'tmmOne', 'tmmSpectrum', 'tmmJacobian', 'tmmHessian', 'tmmPhaseOne',
    'tmmPhaseSpectrum', 'tmmPhaseJacobian', 'tmmPhaseJacobianSpectrum', 'growingEval',
]) {
    assert.ok(!(name in js) && !(name in wasm), name);
}
assert.equal(oldModule.rta, js.rta);
assert.equal(oldPhase.phase, js.phase);
assert.throws(() => wasm.monitorCurve(550, 0, [1, 0], [1.5, 0], [], [2, 0], [50]), TypeError);
assert.throws(() => wasm.depositionSpectra([550], [[1, 0]], [[1.5, 0]], [[[2, 0]]], [50], 0), TypeError);

// The four low-level helpers survived the migration. Compose them and
// compare to phase and phaseJacobian on the same dispersive stack.
const i = 2, lambda = LAMBDAS[i], angle = 30;
const stack = pointJetStack(i);
const options = {
    wavelengthJet: js.wavelengthOmegaJet(lambda, js.omegaFromLambdaNm(lambda)),
    thetaDeg: angle,
    polarization: 's',
    incidentIndexJet: stack.incident.n,
    substrateIndexJet: stack.substrate.n,
    layers: stack.layers.map(({ n, d }) => ({ indexJet: n, thicknessNm: d })),
};
const warn = console.warn;
try {
    console.warn = message => assert.fail(message);
    const jets = js.tmmCoefficientJets(options);
    const full = js.tmmCoefficientThicknessJets(options);
    const current = js.coefficientThicknessJets(stack, lambda, { angle, pol: 's' });
    assert.deepEqual(full.reflectionThickness, current.reflectionThickness);
    assert.deepEqual(jets, js.coefficientJets(stack, lambda, { angle, pol: 's' }));
    js.coefficientPhaseDispersion(jets.transmission, jets.transmissionLogScale);
    js.coefficientPhaseThicknessDerivatives(full.reflection, full.reflectionThickness);
} finally {
    console.warn = warn;
}
console.log('PASS : JavaScript and WebAssembly migration and coefficient jets');

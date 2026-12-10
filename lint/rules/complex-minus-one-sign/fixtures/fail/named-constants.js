// target: lib/lapack/zlatdf/lib/base.js
// expect: positiveZero
import Complex128 from '@stdlib/complex/float64/ctor';

const ONE = 1.0;
const ZERO = 0.0;
const MCONE = new Complex128( -ONE, ZERO );

export default MCONE;

// target: lib/lapack/zfoo/lib/base.js
// Module-level scalar and scratch, set before each call.
import zscal from '../../../blas/zscal/lib/base.js';

const SCALAR = { 're': 0.0, 'im': 0.0 };
const CONE = new Complex128( 1.0, 0.0 );
const TAU = new Complex128Array( 1 );

function zfoo( N, x, tauR, tauI ) {
	reinterpret( TAU, 0 ).fill( 0.0 );
	SCALAR.re = tauR;
	SCALAR.im = -tauI;
	zscal( N, SCALAR, x, 1, 0 );
	zscal( N, CONE, x, 1, 0 );
}

export default zfoo;

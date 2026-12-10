// target: lib/lapack/zfoo/lib/base.js
// expect: scalar
// A scalar argument built on every call.
import zscal from '../../../blas/zscal/lib/base.js';

function zfoo( N, x, tauR, tauI ) {
	zscal( N, new Complex128( tauR, -tauI ), x, 1, 0 );
}

export default zfoo;

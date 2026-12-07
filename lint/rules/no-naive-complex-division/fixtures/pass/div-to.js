// target: lib/lapack/zgtts2/lib/base.js
import cmplx from './../../../../cmplx.js';

const CDIV = new Float64Array( 2 );

function quotient( ar, ai, br, bi ) {
	cmplx.divTo( CDIV, 0, ar, ai, br, bi );
	return CDIV[ 0 ] + CDIV[ 1 ];
}

export default quotient;

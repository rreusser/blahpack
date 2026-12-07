// target: lib/lapack/zlaesy/lib/base.js
import cmplx from '../../../cmplx.js';

const CSQRT = new Float64Array( 2 );

function root( re, im ) {
	cmplx.sqrtTo( CSQRT, 0, re, im );
	return CSQRT[ 0 ];
}

export default root;

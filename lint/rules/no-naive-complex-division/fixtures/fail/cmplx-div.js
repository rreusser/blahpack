// target: lib/lapack/zlasyf_aa/lib/base.js
// expect: alloc
import cmplx from './../../../../cmplx.js';

function ratio( a, b ) {
	return cmplx.div( a, b );
}

export default ratio;

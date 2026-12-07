// target: lib/lapack/zlaesy/lib/base.js
// expect: alloc
import cdiv from '@stdlib/complex/float64/base/div';

function ratio( a, b ) {
	return cdiv( a, b );
}

export default ratio;

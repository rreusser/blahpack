// target: lib/lapack/zlacn2/lib/base.js
// expect: stdlibCabs
import cabs from '@stdlib/math/base/special/cabs/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';

function modulus( re, im ) {
	return cabs( new Complex128( re, im ) );
}

export default modulus;

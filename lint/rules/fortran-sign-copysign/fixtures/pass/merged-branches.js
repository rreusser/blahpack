// target: lib/lapack/dla_geamv/lib/base.js
// The reference calls SIGN four times, in two copies of each loop (INCX = 1 and
// INCX != 1); the translation walks x with a stride in one loop.
import { copysign } from '../../../util.js';

function perturb( y, iy, yiy, safe1, trans ) {
	if ( trans ) {
		y[ iy ] = yiy + copysign( safe1, yiy );
	} else {
		y[ iy ] = yiy + copysign( safe1, yiy );
	}
}

export default perturb;

// target: lib/lapack/zlansy/lib/base.js
import { hypot } from './../../../util.js';

function modulus( re, im ) {
	return hypot( re, im );
}

export default modulus;

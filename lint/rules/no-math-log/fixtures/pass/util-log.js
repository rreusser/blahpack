// target: lib/lapack/dlarre/lib/base.js
import { log } from './../../../util.js';

function rtol( n, eps ) {
	return log( n ) * 4.0 * eps;
}

export default rtol;

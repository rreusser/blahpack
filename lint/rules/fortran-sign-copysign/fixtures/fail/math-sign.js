// target: lib/lapack/dsterf/lib/base.js
// expect: mathSign
import { copysign } from '../../../util.js';

function step( p, rte, sigma, r ) {
	const a = copysign( r, sigma );
	return p - ( rte / ( sigma + ( Math.abs( r ) * ( Math.sign( sigma ) || 1.0 ) ) ) ) + a;
}

export default step;

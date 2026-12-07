// target: lib/lapack/zlaesy/lib/base.js
// expect: local
import { hypot } from '../../../util.js';

function csqrt( re, im, out ) {
	const r = hypot( re, im );
	const t = Math.sqrt( ( Math.abs( re ) + r ) / 2.0 );
	if ( re >= 0.0 ) {
		out[ 0 ] = t;
		out[ 1 ] = im / ( 2.0 * t );
	} else {
		out[ 0 ] = Math.abs( im ) / ( 2.0 * t );
		out[ 1 ] = ( im >= 0.0 ) ? t : -t;
	}
}

export default csqrt;

// target: lib/blas/ztrsm/lib/base.js
// expect: smith
function cdiv2( ar, ai, br, bi, out ) {
	let r;
	let d;
	if ( Math.abs( br ) >= Math.abs( bi ) ) {
		r = bi / br;
		d = br + ( bi * r );
		out[ 0 ] = ( ar + ( ai * r ) ) / d;
		out[ 1 ] = ( ai - ( ar * r ) ) / d;
	} else {
		r = br / bi;
		d = bi + ( br * r );
		out[ 0 ] = ( ( ar * r ) + ai ) / d;
		out[ 1 ] = ( ( ai * r ) - ar ) / d;
	}
	return out;
}

export default cdiv2;

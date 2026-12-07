// target: lib/cmplx.js
function cdivTo( out, oo, ar, ai, br, bi ) {
	let r;
	let d;
	if ( Math.abs( bi ) <= Math.abs( br ) ) {
		r = bi / br;
		d = br + ( bi * r );
		out[ oo ] = ( ar + ( ai * r ) ) / d;
		out[ oo + 1 ] = ( ai - ( ar * r ) ) / d;
	} else {
		r = br / bi;
		d = bi + ( br * r );
		out[ oo ] = ( ( ar * r ) + ai ) / d;
		out[ oo + 1 ] = ( ( ai * r ) - ar ) / d;
	}
	return out;
}

export default cdivTo;

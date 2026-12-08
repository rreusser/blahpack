// Prototype: exact left-to-right Blue order (bit-identical to reference DNRM2 3.12.1).
// Fast path: while every element is "medium" (TSML <= |x| <= TBIG) or exactly zero,
// the reference only ever touches amed, so the sum is one sequential chain
// s = s + x*x. The first element outside that class sends the call to the full
// Blue loop from the start (exact, same as v0-reference).
const TSML = 1.4916681462400413e-154;  // 2^-511
const TBIG = 1.9979190722022350e+146;  // 2^486
const SSML = 4.4989137945431964e+161;  // 2^537
const SBIG = 1.1113793747425387e-162;  // 2^-538
// |v| in [TSML, TBIG]  <=>  v*v in [2^-1022, 2^972] (squares of the boundary
// values are exact; see report).
const QLO = 2.2250738585072014e-308;   // 2^-1022
const QHI = TBIG * TBIG;               // 2^972 (exact)

// blue( N, x, stride, offset[, i0, amed0] ): the reference loop, optionally resumed at
// element i0 with amed = amed0 (exact when elements 0..i0-1 were all medium or zero:
// those touched only amed, and zeros add 0 to asml).
function blue( N, x, stride, offset, i0 = 0, amed0 = 0.0 ) {
	let notbig = true, asml = 0.0, amed = amed0, abig = 0.0, ymin, ymax, scl, sumsq, ax, ix = offset + ( i0 * stride ), i;
	for ( i = i0; i < N; i++ ) {
		ax = Math.abs( x[ ix ] );
		if ( ax > TBIG ) {
			abig += ( ax * SBIG ) * ( ax * SBIG );
			notbig = false;
		} else if ( ax < TSML ) {
			if ( notbig ) {
				asml += ( ax * SSML ) * ( ax * SSML );
			}
		} else {
			amed += ax * ax;
		}
		ix += stride;
	}
	if ( abig > 0.0 ) {
		if ( amed > 0.0 || amed !== amed ) {
			abig += ( amed * SBIG ) * SBIG;
		}
		scl = 1.0 / SBIG;
		sumsq = abig;
	} else if ( asml > 0.0 ) {
		if ( amed > 0.0 || amed !== amed ) {
			amed = Math.sqrt( amed );
			asml = Math.sqrt( asml ) / SSML;
			if ( asml > amed ) { ymin = amed; ymax = asml; } else { ymin = asml; ymax = amed; }
			scl = 1.0;
			sumsq = ymax * ymax * ( 1.0 + ( ( ymin / ymax ) * ( ymin / ymax ) ) );
		} else {
			scl = 1.0 / SSML;
			sumsq = asml;
		}
	} else {
		scl = 1.0;
		sumsq = amed;
	}
	return scl * Math.sqrt( sumsq );
}

function dnrm2( N, x, stride, offset ) {
	let s, v, q, ix, i;
	if ( N <= 0 ) {
		return 0.0;
	}
	s = 0.0;
	ix = offset;
	for ( i = 0; i < N; i++ ) {
		v = x[ ix ];
		q = v * v;
		if ( !( q >= QLO && q <= QHI ) && v !== 0.0 ) {
			return blue( N, x, stride, offset );
		}
		s += q;
		ix += stride;
	}
	return Math.sqrt( s );
}
export { blue };
export default dnrm2;

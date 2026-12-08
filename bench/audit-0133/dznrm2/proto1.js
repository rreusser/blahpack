// Prototype: exact left-to-right Blue order (bit-identical to reference DZNRM2 3.12.1).
// Fast path: while every component is "medium" (TSML <= |v| <= TBIG) or exactly
// zero, the reference only touches amed: one sequential chain s = s + re^2, then
// s = s + im^2, per element. The first other component restarts in the full Blue
// loop (with the reference's combine step, which v0-reference.js does not have).
import { reinterpret } from '../../../lib/util.js';
const TSML = 1.4916681462400413e-154;  // 2^-511
const TBIG = 1.9979190722022350e+146;  // 2^486
const SSML = 4.4989137945431964e+161;  // 2^537
const SBIG = 1.1113793747425387e-162;  // 2^-538
const QLO = 2.2250738585072014e-308;   // 2^-1022 = TSML^2
const QHI = TBIG * TBIG;               // 2^972

// blue( N, xv, step, ix[, i0, amed0] ): reference loop over complex elements i0..N-1 starting at
// double index ix, amed = amed0 (exact resume when every earlier component was medium or zero).
export function blue( N, xv, step, ix, i0 = 0, amed0 = 0.0 ) {
	let notbig = true, asml = 0.0, amed = amed0, abig = 0.0, ymin, ymax, scl, sumsq, ax, i;
	for ( i = i0; i < N; i++ ) {
		ax = Math.abs( xv[ ix ] );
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
		ax = Math.abs( xv[ ix + 1 ] );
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
		ix += step;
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

function dznrm2( N, x, strideX, offsetX ) {
	let s, re, im, qr, qi, ix, i;
	if ( N <= 0 ) {
		return 0.0;
	}
	const xv = reinterpret( x, 0 );
	const step = 2 * strideX;
	s = 0.0;
	ix = 2 * offsetX;
	for ( i = 0; i < N; i++ ) {
		re = xv[ ix ];
		im = xv[ ix + 1 ];
		qr = re * re;
		qi = im * im;
		if ( !( ( ( qr >= QLO && qr <= QHI ) || re === 0.0 ) && ( ( qi >= QLO && qi <= QHI ) || im === 0.0 ) ) ) {
			return blue( N, xv, step, 2 * offsetX );
		}
		s = s + qr + qi;
		ix += step;
	}
	return Math.sqrt( s );
}
export default dznrm2;

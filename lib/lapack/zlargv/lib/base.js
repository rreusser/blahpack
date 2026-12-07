/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-depth, max-statements */

// MODULES //

import { reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import dlapy2 from '../../dlapy2/lib/base.js';
import mixed from '../../../mixed.js';


// VARIABLES //

const SAFMIN = dlamch( 'safe-minimum' );
const EPS = dlamch( 'epsilon' );
const BASE = dlamch( 'base' );

// SAFMN2 = BASE**INT( LOG( SAFMIN / EPS ) / LOG( BASE ) / TWO ) = 2^-484. The
// formula, not its value: a precomputed 2^-511 went unnoticed (ticket 0089).
const SAFMN2 = Math.pow( BASE, Math.trunc( Math.log( SAFMIN / EPS ) / Math.log( BASE ) / 2.0 ) );

// SAFMX2 = 1 / SAFMN2:
const SAFMX2 = 1.0 / SAFMN2;


// MAIN //

/**
* Generates a vector of complex plane rotations with real cosines and.
* complex sines.
*
* For `i = 0, 1, ..., N-1`:
*
* ```text
*   (        c(i)   s(i) ) ( x(i) ) = ( r(i) )
*   ( -conj(s(i))   c(i) ) ( y(i) ) = (   0  )
* ```
*
* where `c(i)^2 + |s(i)|^2 = 1`.
*
* On exit, `x` is overwritten by `r`, `y` is overwritten by the complex
* sines, and `c` receives the real cosines of the plane rotations.
*
* @private
* @param {NonNegativeInteger} N - number of plane rotations to generate
* @param {Complex128Array} x - input/output complex vector x
* @param {integer} strideX - stride for `x` (in complex elements)
* @param {NonNegativeInteger} offsetX - starting index for `x` (in complex elements)
* @param {Complex128Array} y - input/output complex vector y
* @param {integer} strideY - stride for `y` (in complex elements)
* @param {NonNegativeInteger} offsetY - starting index for `y` (in complex elements)
* @param {Float64Array} c - output vector for cosines
* @param {integer} strideC - stride for `c`
* @param {NonNegativeInteger} offsetC - starting index for `c`
* @returns {Float64Array}
*/
function zlargv( N, x, strideX, offsetX, y, strideY, offsetY, c, strideC, offsetC ) { // eslint-disable-line max-len, max-params
	let f2srt, count, scale, fsr, fsi, gsr, gsi, ffr, ffi, tsr, tsi, tdr, tdi;
	let f2s, g2s, cs, di, dr, f2, g2, ic, ix, iy, fr, fi, gr, gi, rr, ri, sr;
	let si, d, i, j, t;

	// Float64Array views of the complex arrays
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );

	// Convert complex strides/offsets to Float64 strides/offsets
	const sx = strideX * 2;
	const sy = strideY * 2;
	ix = offsetX * 2;
	iy = offsetY * 2;
	ic = offsetC;

	for ( i = 0; i < N; i += 1 ) {
		fr = xv[ ix ];
		fi = xv[ ix + 1 ];
		gr = yv[ iy ];
		gi = yv[ iy + 1 ];

		// scale = max( ABS1(f), ABS1(g) )
		scale = Math.max( Math.max( Math.abs( fr ), Math.abs( fi ) ), Math.max( Math.abs( gr ), Math.abs( gi ) ) ); // eslint-disable-line max-len

		// Fs = f, gs = g (will be scaled copies)
		fsr = fr;
		fsi = fi;
		gsr = gr;
		gsi = gi;
		count = 0;

		if ( scale >= SAFMX2 ) {
			// Scale down to avoid overflow
			while ( scale >= SAFMX2 && count < 20 ) {
				count += 1;

				// FS = FS*SAFMN2, GS = GS*SAFMN2
				t = mixed.rmulRe( SAFMN2, fsr, fsi );
				fsi = mixed.rmulIm( SAFMN2, fsr, fsi );
				fsr = t;
				t = mixed.rmulRe( SAFMN2, gsr, gsi );
				gsi = mixed.rmulIm( SAFMN2, gsr, gsi );
				gsr = t;
				scale *= SAFMN2;
			}
		} else if ( scale <= SAFMN2 ) {
			if ( gr === 0.0 && gi === 0.0 ) {
				// G == CZERO: cs = 1, sn = 0, r = f
				c[ ic ] = 1.0;
				yv[ iy ] = 0.0;
				yv[ iy + 1 ] = 0.0;
				xv[ ix ] = fr;
				xv[ ix + 1 ] = fi;
				ic += strideC;
				iy += sy;
				ix += sx;
				continue;
			}

			// Scale up to avoid underflow
			while ( scale <= SAFMN2 ) {
				count -= 1;

				// FS = FS*SAFMX2, GS = GS*SAFMX2
				t = mixed.rmulRe( SAFMX2, fsr, fsi );
				fsi = mixed.rmulIm( SAFMX2, fsr, fsi );
				fsr = t;
				t = mixed.rmulRe( SAFMX2, gsr, gsi );
				gsi = mixed.rmulIm( SAFMX2, gsr, gsi );
				gsr = t;
				scale *= SAFMX2;
			}
		}

		// f2 = ABSSQ(fs) = re(fs)^2 + im(fs)^2
		f2 = ( fsr * fsr ) + ( fsi * fsi );

		// g2 = ABSSQ(gs) = re(gs)^2 + im(gs)^2
		g2 = ( gsr * gsr ) + ( gsi * gsi );

		if ( f2 <= Math.max( g2, 1.0 ) * SAFMIN ) {
			// F is very small
			if ( fr === 0.0 && fi === 0.0 ) {
				// F == CZERO
				cs = 0.0;

				// R = dlapy2(re(g), im(g))
				rr = dlapy2( gr, gi );
				ri = 0.0;

				// d = dlapy2(re(gs), im(gs))
				d = dlapy2( gsr, gsi );

				// Sn = conj(gs)/d = (re(gs)/d, -im(gs)/d)
				sr = gsr / d;
				si = -gsi / d;
			} else {
				// F is nonzero but very small relative to g
				f2s = dlapy2( fsr, fsi );
				g2s = Math.sqrt( g2 );
				cs = f2s / g2s;

				// Make sure abs(ff) = 1 by normalizing f
				if ( Math.max( Math.abs( fr ), Math.abs( fi ) ) > 1.0 ) {
					d = dlapy2( fr, fi );
					ffr = fr / d;
					ffi = fi / d;
				} else {
					dr = SAFMX2 * fr;
					di = SAFMX2 * fi;
					d = dlapy2( dr, di );
					ffr = dr / d;
					ffi = di / d;
				}

				// Sn = ff * conj(gs)/g2s
				// conj(gs)/g2s = (re(gs)/g2s, -im(gs)/g2s)
				tsr = gsr / g2s;
				tsi = -gsi / g2s;

				// Sn = ff * (tsr, tsi)
				sr = ( ffr * tsr ) - ( ffi * tsi );
				si = ( ffr * tsi ) + ( ffi * tsr );

				// R = CS*F + SN*G: a real times a complex, plus a complex product
				rr = mixed.rmulRe( cs, fr, fi ) + ( ( sr * gr ) - ( si * gi ) );
				ri = mixed.rmulIm( cs, fr, fi ) + ( ( sr * gi ) + ( si * gr ) );
			}
		} else {
			// Most common case: neither f2 nor f2/g2 < SAFMIN
			f2srt = Math.sqrt( 1.0 + ( g2 / f2 ) );

			// R = f2srt * fs (complex multiply by real)
			rr = f2srt * fsr;
			ri = f2srt * fsi;

			cs = 1.0 / f2srt;
			d = f2 + g2;

			// Sn = (r/d) * conj(gs)
			tdr = rr / d;
			tdi = ri / d;

			// Multiply by conj(gs) = (gsr, -gsi)
			sr = ( tdr * gsr ) + ( tdi * gsi );
			si = ( -tdr * gsi ) + ( tdi * gsr );

			// Undo the scaling of r
			if ( count !== 0 ) {
				if ( count > 0 ) {
					for ( j = 0; j < count; j += 1 ) {
						// R = R*SAFMX2
						t = mixed.rmulRe( SAFMX2, rr, ri );
						ri = mixed.rmulIm( SAFMX2, rr, ri );
						rr = t;
					}
				} else {
					for ( j = 0; j < -count; j += 1 ) {
						// R = R*SAFMN2
						t = mixed.rmulRe( SAFMN2, rr, ri );
						ri = mixed.rmulIm( SAFMN2, rr, ri );
						rr = t;
					}
				}
			}
		}

		c[ ic ] = cs;
		yv[ iy ] = sr;
		yv[ iy + 1 ] = si;
		xv[ ix ] = rr;
		xv[ ix + 1 ] = ri;

		ic += strideC;
		iy += sy;
		ix += sx;
	}
	return c;
}


// EXPORTS //

export default zlargv;

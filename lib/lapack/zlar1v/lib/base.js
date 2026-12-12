/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-lines-per-function */

// MODULES //

import { reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import disnan from '../../disnan/lib/base.js';
import mixed from '../../../mixed.js';


// VARIABLES //

const EPS = dlamch( 'precision' );


// MAIN //

/**
* Computes the (scaled) `r`-th column of the inverse of the submatrix in rows `b1` through `bn` of the tridiagonal matrix `L*D*L^T - lambda*I`.
*
* ## Notes
*
* -   The tridiagonal factors `D`, `L`, `LD`, `LLD` are real; the output vector `Z` is complex (matching the back-transformation step used by `zstemr` / `zstegr`), but its imaginary parts are always zero on return.
* -   Scalar outputs (`negcnt`, `ztz`, `mingma`, `r`, `nrminv`, `resid`, `rqcorr`) are written to caller-supplied length-1 typed arrays. `r` is in/out: pass `-1` to select the twist automatically.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix
* @param {integer} b1 - first row of the submatrix (0-based)
* @param {integer} bn - last row of the submatrix (0-based)
* @param {number} lambda - shift (approximate eigenvalue)
* @param {Float64Array} D - diagonal `D` of `L*D*L^T`
* @param {integer} strideD - stride length for `D`
* @param {NonNegativeInteger} offsetD - starting index for `D`
* @param {Float64Array} L - sub-diagonal of the unit lower bidiagonal factor
* @param {integer} strideL - stride length for `L`
* @param {NonNegativeInteger} offsetL - starting index for `L`
* @param {Float64Array} LD - element-wise product `L*D`
* @param {integer} strideLD - stride length for `LD`
* @param {NonNegativeInteger} offsetLD - starting index for `LD`
* @param {Float64Array} LLD - element-wise product `L*D*L`
* @param {integer} strideLLD - stride length for `LLD`
* @param {NonNegativeInteger} offsetLLD - starting index for `LLD`
* @param {number} pivmin - minimum pivot in the Sturm sequence
* @param {number} gaptol - tolerance that determines when a column of the inverse has converged
* @param {Complex128Array} Z - output eigenvector (length `N`)
* @param {integer} strideZ - stride length for `Z`
* @param {NonNegativeInteger} offsetZ - starting index for `Z`
* @param {boolean} wantnc - if `true`, compute `negcnt`
* @param {Int32Array} negcnt - output (length >= 1)
* @param {Float64Array} ztz - output (length >= 1)
* @param {Float64Array} mingma - output (length >= 1)
* @param {Int32Array} r - in/out (length >= 1): twist index (0-based); if `-1` on input (the reference's `R = 0`), the routine selects the best twist; on output, the twist used
* @param {Int32Array} ISUPPZ - output (length >= 2): 0-based support of `Z`: `ISUPPZ[0]` and `ISUPPZ[1]` are the first and last nonzero rows (the reference stores 1-based rows)
* @param {integer} strideISUPPZ - stride length for `ISUPPZ`
* @param {NonNegativeInteger} offsetISUPPZ - starting index for `ISUPPZ`
* @param {Float64Array} nrminv - output (length >= 1)
* @param {Float64Array} resid - output (length >= 1)
* @param {Float64Array} rqcorr - output (length >= 1)
* @param {Float64Array} WORK - workspace (length >= 4*N)
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @returns {Int32Array} `ISUPPZ`
*/
function zlar1v( N, b1, bn, lambda, D, strideD, offsetD, L, strideL, offsetL, LD, strideLD, offsetLD, LLD, strideLLD, offsetLLD, pivmin, gaptol, Z, strideZ, offsetZ, wantnc, negcnt, ztz, mingma, r, ISUPPZ, strideISUPPZ, offsetISUPPZ, nrminv, resid, rqcorr, WORK, strideWork, offsetWork ) {
	let sawnan1, sawnan2, dminus, mgmval, ztzval, dplus, neg1, neg2, tmp, zi;
	let fac, zp, zn, rr, r1, r2, s, i;

	const Zv = reinterpret( Z, 0 );

	// b1, bn and r are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does. r = -1 (the reference's R = 0) selects the twist
	b1 += 1;
	bn += 1;
	const rin = r[ 0 ] + 1;
	if ( rin === 0 ) {
		r1 = b1;
		r2 = bn;
	} else {
		r1 = rin;
		r2 = rin;
	}

	const indlpl = 0;
	const indumn = N;
	const inds = ( 2 * N ) + 1;
	const indp = ( 3 * N ) + 1;

	if ( b1 === 1 ) {
		WORK[ offsetWork + ( ( inds - 1 ) * strideWork ) ] = 0.0;
	} else {
		WORK[ offsetWork + ( ( inds + b1 - 2 ) * strideWork ) ] = LLD[ offsetLLD + ( ( b1 - 2 ) * strideLLD ) ];
	}

	sawnan1 = false;
	neg1 = 0;
	s = WORK[ offsetWork + ( ( inds + b1 - 2 ) * strideWork ) ] - lambda;
	for ( i = b1; i <= r1 - 1; i += 1 ) {
		dplus = D[ offsetD + ( ( i - 1 ) * strideD ) ] + s;
		WORK[ offsetWork + ( ( indlpl + i - 1 ) * strideWork ) ] = LD[ offsetLD + ( ( i - 1 ) * strideLD ) ] / dplus;
		if ( dplus < 0.0 ) {
			neg1 += 1;
		}
		WORK[ offsetWork + ( ( inds + i - 1 ) * strideWork ) ] = s * WORK[ offsetWork + ( ( indlpl + i - 1 ) * strideWork ) ] * L[ offsetL + ( ( i - 1 ) * strideL ) ];
		s = WORK[ offsetWork + ( ( inds + i - 1 ) * strideWork ) ] - lambda;
	}
	sawnan1 = disnan( s );
	if ( !sawnan1 ) {
		for ( i = r1; i <= r2 - 1; i += 1 ) {
			dplus = D[ offsetD + ( ( i - 1 ) * strideD ) ] + s;
			WORK[ offsetWork + ( ( indlpl + i - 1 ) * strideWork ) ] = LD[ offsetLD + ( ( i - 1 ) * strideLD ) ] / dplus;
			WORK[ offsetWork + ( ( inds + i - 1 ) * strideWork ) ] = s * WORK[ offsetWork + ( ( indlpl + i - 1 ) * strideWork ) ] * L[ offsetL + ( ( i - 1 ) * strideL ) ];
			s = WORK[ offsetWork + ( ( inds + i - 1 ) * strideWork ) ] - lambda;
		}
		sawnan1 = disnan( s );
	}

	if ( sawnan1 ) {
		neg1 = 0;
		s = WORK[ offsetWork + ( ( inds + b1 - 2 ) * strideWork ) ] - lambda;
		for ( i = b1; i <= r1 - 1; i += 1 ) {
			dplus = D[ offsetD + ( ( i - 1 ) * strideD ) ] + s;
			if ( Math.abs( dplus ) < pivmin ) {
				dplus = -pivmin;
			}
			WORK[ offsetWork + ( ( indlpl + i - 1 ) * strideWork ) ] = LD[ offsetLD + ( ( i - 1 ) * strideLD ) ] / dplus;
			if ( dplus < 0.0 ) {
				neg1 += 1;
			}
			WORK[ offsetWork + ( ( inds + i - 1 ) * strideWork ) ] = s * WORK[ offsetWork + ( ( indlpl + i - 1 ) * strideWork ) ] * L[ offsetL + ( ( i - 1 ) * strideL ) ];
			if ( WORK[ offsetWork + ( ( indlpl + i - 1 ) * strideWork ) ] === 0.0 ) {
				WORK[ offsetWork + ( ( inds + i - 1 ) * strideWork ) ] = LLD[ offsetLLD + ( ( i - 1 ) * strideLLD ) ];
			}
			s = WORK[ offsetWork + ( ( inds + i - 1 ) * strideWork ) ] - lambda;
		}
		for ( i = r1; i <= r2 - 1; i += 1 ) {
			dplus = D[ offsetD + ( ( i - 1 ) * strideD ) ] + s;
			if ( Math.abs( dplus ) < pivmin ) {
				dplus = -pivmin;
			}
			WORK[ offsetWork + ( ( indlpl + i - 1 ) * strideWork ) ] = LD[ offsetLD + ( ( i - 1 ) * strideLD ) ] / dplus;
			WORK[ offsetWork + ( ( inds + i - 1 ) * strideWork ) ] = s * WORK[ offsetWork + ( ( indlpl + i - 1 ) * strideWork ) ] * L[ offsetL + ( ( i - 1 ) * strideL ) ];
			if ( WORK[ offsetWork + ( ( indlpl + i - 1 ) * strideWork ) ] === 0.0 ) {
				WORK[ offsetWork + ( ( inds + i - 1 ) * strideWork ) ] = LLD[ offsetLLD + ( ( i - 1 ) * strideLLD ) ];
			}
			s = WORK[ offsetWork + ( ( inds + i - 1 ) * strideWork ) ] - lambda;
		}
	}

	sawnan2 = false;
	neg2 = 0;
	WORK[ offsetWork + ( ( indp + bn - 2 ) * strideWork ) ] = D[ offsetD + ( ( bn - 1 ) * strideD ) ] - lambda;
	for ( i = bn - 1; i >= r1; i -= 1 ) {
		dminus = LLD[ offsetLLD + ( ( i - 1 ) * strideLLD ) ] + WORK[ offsetWork + ( ( indp + i - 1 ) * strideWork ) ];
		tmp = D[ offsetD + ( ( i - 1 ) * strideD ) ] / dminus;
		if ( dminus < 0.0 ) {
			neg2 += 1;
		}
		WORK[ offsetWork + ( ( indumn + i - 1 ) * strideWork ) ] = L[ offsetL + ( ( i - 1 ) * strideL ) ] * tmp;
		WORK[ offsetWork + ( ( indp + i - 2 ) * strideWork ) ] = ( WORK[ offsetWork + ( ( indp + i - 1 ) * strideWork ) ] * tmp ) - lambda;
	}
	tmp = WORK[ offsetWork + ( ( indp + r1 - 2 ) * strideWork ) ];
	sawnan2 = disnan( tmp );

	// Note: sawnan2 rerun is unreachable in IEEE 754 double precision without handcrafted `LLD` values.
	if ( sawnan2 ) {
		neg2 = 0;
		for ( i = bn - 1; i >= r1; i -= 1 ) {
			dminus = LLD[ offsetLLD + ( ( i - 1 ) * strideLLD ) ] + WORK[ offsetWork + ( ( indp + i - 1 ) * strideWork ) ];
			if ( Math.abs( dminus ) < pivmin ) {
				dminus = -pivmin;
			}
			tmp = D[ offsetD + ( ( i - 1 ) * strideD ) ] / dminus;
			if ( dminus < 0.0 ) {
				neg2 += 1;
			}
			WORK[ offsetWork + ( ( indumn + i - 1 ) * strideWork ) ] = L[ offsetL + ( ( i - 1 ) * strideL ) ] * tmp;
			WORK[ offsetWork + ( ( indp + i - 2 ) * strideWork ) ] = ( WORK[ offsetWork + ( ( indp + i - 1 ) * strideWork ) ] * tmp ) - lambda;
			if ( tmp === 0.0 ) {
				WORK[ offsetWork + ( ( indp + i - 2 ) * strideWork ) ] = D[ offsetD + ( ( i - 1 ) * strideD ) ] - lambda;
			}
		}
	}

	mgmval = WORK[ offsetWork + ( ( inds + r1 - 2 ) * strideWork ) ] + WORK[ offsetWork + ( ( indp + r1 - 2 ) * strideWork ) ];
	if ( mgmval < 0.0 ) {
		neg1 += 1;
	}
	if ( wantnc ) {
		negcnt[ 0 ] = neg1 + neg2;
	} else {
		negcnt[ 0 ] = -1;
	}
	if ( Math.abs( mgmval ) === 0.0 ) {
		mgmval = EPS * WORK[ offsetWork + ( ( inds + r1 - 2 ) * strideWork ) ];
	}
	rr = r1;
	for ( i = r1; i <= r2 - 1; i += 1 ) {
		tmp = WORK[ offsetWork + ( ( inds + i - 1 ) * strideWork ) ] + WORK[ offsetWork + ( ( indp + i - 1 ) * strideWork ) ];
		if ( tmp === 0.0 ) {
			tmp = EPS * WORK[ offsetWork + ( ( inds + i - 1 ) * strideWork ) ];
		}
		if ( Math.abs( tmp ) <= Math.abs( mgmval ) ) {
			mgmval = tmp;
			rr = i + 1;
		}
	}

	ISUPPZ[ offsetISUPPZ ] = b1 - 1;
	ISUPPZ[ offsetISUPPZ + strideISUPPZ ] = bn - 1;
	zp = 2 * ( offsetZ + ( ( rr - 1 ) * strideZ ) );
	Zv[ zp ] = 1.0;
	Zv[ zp + 1 ] = 0.0;
	ztzval = 1.0;

	// Every Z(I) is CONE, ZERO or a finite real times an earlier Z, so its imaginary part is always +-0. Then ABS( Z(I) ) is |re| and DBLE( Z(I)*Z(I) ) is re*re, bit for bit, which the code below uses.

	// Backward substitution (upper part of vector).
	if ( !sawnan1 && !sawnan2 ) {
		for ( i = rr - 1; i >= b1; i -= 1 ) {
			zp = 2 * ( offsetZ + ( ( i - 1 ) * strideZ ) );
			zi = 2 * ( offsetZ + ( i * strideZ ) );
			// Z = -( WORK*Z ): a real times a complex value (ticket 0152)
			fac = WORK[ offsetWork + ( ( indlpl + i - 1 ) * strideWork ) ];
			Zv[ zp ] = -mixed.rmulRe( fac, Zv[ zi ], Zv[ zi + 1 ] );
			Zv[ zp + 1 ] = -mixed.rmulIm( fac, Zv[ zi ], Zv[ zi + 1 ] );
			if ( ( Math.abs( Zv[ zp ] ) + Math.abs( Zv[ zi ] ) ) * Math.abs( LD[ offsetLD + ( ( i - 1 ) * strideLD ) ] ) < gaptol ) {
				Zv[ zp ] = 0.0;
				Zv[ zp + 1 ] = 0.0;
				ISUPPZ[ offsetISUPPZ ] = i;
				break;
			}
			ztzval += Zv[ zp ] * Zv[ zp ];
		}
	} else {
		for ( i = rr - 1; i >= b1; i -= 1 ) {
			zp = 2 * ( offsetZ + ( ( i - 1 ) * strideZ ) );
			zi = 2 * ( offsetZ + ( i * strideZ ) );
			if ( Zv[ zi ] === 0.0 && Zv[ zi + 1 ] === 0.0 ) {
				// Z(I) = -( ( LD(I+1)/LD(I) )*Z(I+2) ): a real times a complex value (ticket 0152)
				fac = LD[ offsetLD + ( i * strideLD ) ] / LD[ offsetLD + ( ( i - 1 ) * strideLD ) ];
				zn = 2 * ( offsetZ + ( ( i + 1 ) * strideZ ) );
				Zv[ zp ] = -mixed.rmulRe( fac, Zv[ zn ], Zv[ zn + 1 ] );
				Zv[ zp + 1 ] = -mixed.rmulIm( fac, Zv[ zn ], Zv[ zn + 1 ] );
			} else {
				// Z(I) = -( WORK*Z(I+1) )
				fac = WORK[ offsetWork + ( ( indlpl + i - 1 ) * strideWork ) ];
				Zv[ zp ] = -mixed.rmulRe( fac, Zv[ zi ], Zv[ zi + 1 ] );
				Zv[ zp + 1 ] = -mixed.rmulIm( fac, Zv[ zi ], Zv[ zi + 1 ] );
			}
			if ( ( Math.abs( Zv[ zp ] ) + Math.abs( Zv[ zi ] ) ) * Math.abs( LD[ offsetLD + ( ( i - 1 ) * strideLD ) ] ) < gaptol ) {
				Zv[ zp ] = 0.0;
				Zv[ zp + 1 ] = 0.0;
				ISUPPZ[ offsetISUPPZ ] = i;
				break;
			}
			ztzval += Zv[ zp ] * Zv[ zp ];
		}
	}

	// Forward substitution (lower part of vector).
	if ( !sawnan1 && !sawnan2 ) {
		for ( i = rr; i <= bn - 1; i += 1 ) {
			zp = 2 * ( offsetZ + ( i * strideZ ) );
			zi = 2 * ( offsetZ + ( ( i - 1 ) * strideZ ) );
			// Z = -( WORK*Z ): a real times a complex value (ticket 0152)
			fac = WORK[ offsetWork + ( ( indumn + i - 1 ) * strideWork ) ];
			Zv[ zp ] = -mixed.rmulRe( fac, Zv[ zi ], Zv[ zi + 1 ] );
			Zv[ zp + 1 ] = -mixed.rmulIm( fac, Zv[ zi ], Zv[ zi + 1 ] );
			if ( ( Math.abs( Zv[ zi ] ) + Math.abs( Zv[ zp ] ) ) * Math.abs( LD[ offsetLD + ( ( i - 1 ) * strideLD ) ] ) < gaptol ) {
				Zv[ zp ] = 0.0;
				Zv[ zp + 1 ] = 0.0;
				ISUPPZ[ offsetISUPPZ + strideISUPPZ ] = i - 1;
				break;
			}
			ztzval += Zv[ zp ] * Zv[ zp ];
		}
	} else {
		for ( i = rr; i <= bn - 1; i += 1 ) {
			zp = 2 * ( offsetZ + ( i * strideZ ) );
			zi = 2 * ( offsetZ + ( ( i - 1 ) * strideZ ) );
			if ( Zv[ zi ] === 0.0 && Zv[ zi + 1 ] === 0.0 ) {
				// Z(I+1) = -( ( LD(I-1)/LD(I) )*Z(I-1) ): a real times a complex value (ticket 0152)
				fac = LD[ offsetLD + ( ( i - 2 ) * strideLD ) ] / LD[ offsetLD + ( ( i - 1 ) * strideLD ) ];
				zn = 2 * ( offsetZ + ( ( i - 2 ) * strideZ ) );
				Zv[ zp ] = -mixed.rmulRe( fac, Zv[ zn ], Zv[ zn + 1 ] );
				Zv[ zp + 1 ] = -mixed.rmulIm( fac, Zv[ zn ], Zv[ zn + 1 ] );
			} else {
				// Z(I+1) = -( WORK*Z(I) )
				fac = WORK[ offsetWork + ( ( indumn + i - 1 ) * strideWork ) ];
				Zv[ zp ] = -mixed.rmulRe( fac, Zv[ zi ], Zv[ zi + 1 ] );
				Zv[ zp + 1 ] = -mixed.rmulIm( fac, Zv[ zi ], Zv[ zi + 1 ] );
			}
			if ( ( Math.abs( Zv[ zi ] ) + Math.abs( Zv[ zp ] ) ) * Math.abs( LD[ offsetLD + ( ( i - 1 ) * strideLD ) ] ) < gaptol ) {
				Zv[ zp ] = 0.0;
				Zv[ zp + 1 ] = 0.0;
				ISUPPZ[ offsetISUPPZ + strideISUPPZ ] = i - 1;
				break;
			}
			ztzval += Zv[ zp ] * Zv[ zp ];
		}
	}

	tmp = 1.0 / ztzval;
	ztz[ 0 ] = ztzval;
	mingma[ 0 ] = mgmval;
	r[ 0 ] = rr - 1;
	nrminv[ 0 ] = Math.sqrt( tmp );
	resid[ 0 ] = Math.abs( mgmval ) * nrminv[ 0 ];
	rqcorr[ 0 ] = mgmval * tmp;
	return ISUPPZ;
}


// EXPORTS //

export default zlar1v;

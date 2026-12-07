/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import mixed from '../../../mixed.js';
import { reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';


// MAIN //

/**
* Multiplies a complex matrix by a real scalar CTO/CFROM, handling overflow.
* carefully via iterative scaling.
*
* @private
* @param {('general'|'lower'|'upper'|'upper-hessenberg'|'lower-band'|'upper-band'|'band')} type - `'general'`, `'lower'`, `'upper'`, `'upper-hessenberg'`, `'lower-band'`, `'upper-band'`, or `'band'`
* @param {integer} kl - lower bandwidth (for banded types)
* @param {integer} ku - upper bandwidth (for banded types)
* @param {number} cfrom - scale denominator (must be nonzero)
* @param {number} cto - scale numerator
* @param {NonNegativeInteger} M - rows
* @param {NonNegativeInteger} N - columns
* @param {Complex128Array} A - complex matrix
* @param {integer} strideA1 - first dimension stride (in complex elements)
* @param {integer} strideA2 - second dimension stride (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (in complex elements)
* @returns {integer} 0 on success
*/
function zlascl( type, kl, ku, cfrom, cto, M, N, A, strideA1, strideA2, offsetA ) {
	let cfromc, cfrom1, itype, ctoc, cto1, done, iMax, iMin, mul, ai, k1, k2;
	let xr, xi;
	let k3, k4, i, j;

	// Determine itype
	if ( type === 'general' ) {
		itype = 0;
	} else if ( type === 'lower' ) {
		itype = 1;
	} else if ( type === 'upper' ) {
		itype = 2;
	} else if ( type === 'upper-hessenberg' ) {
		itype = 3;
	} else if ( type === 'lower-band' ) {
		itype = 4;
	} else if ( type === 'upper-band' ) {
		itype = 5;
	} else if ( type === 'band' ) {
		itype = 6;
	} else {
		return -1;
	}

	// Quick return
	if ( N === 0 || M === 0 ) {
		return 0;
	}

	// Get machine parameters
	const smlnum = dlamch( 'safe-minimum' );
	const bignum = 1.0 / smlnum;

	// Get Float64 view and convert strides/offset
	const Av = reinterpret( A, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const oA = offsetA * 2;

	cfromc = cfrom;
	ctoc = cto;

	// Iterative scaling loop (while-loop pattern from GO TO 10)
	done = false;
	while ( !done ) {
		cfrom1 = cfromc * smlnum;
		if ( cfrom1 === cfromc ) {
			// cfromc is an inf
			mul = ctoc / cfromc;
			done = true;
		} else {
			cto1 = ctoc / bignum;
			if ( cto1 === ctoc ) {
				// ctoc is either 0 or an inf
				mul = ctoc;
				done = true;
				cfromc = 1.0;
			} else if ( Math.abs( cfrom1 ) > Math.abs( ctoc ) && ctoc !== 0.0 ) {
				mul = smlnum;
				done = false;
				cfromc = cfrom1;
			} else if ( Math.abs( cto1 ) > Math.abs( cfromc ) ) {
				mul = bignum;
				done = false;
				ctoc = cto1;
			} else {
				mul = ctoc / cfromc;
				done = true;
				if ( mul === 1.0 ) {
					return 0;
				}
			}
		}

		if ( itype === 0 ) {
			// Full matrix
			for ( j = 0; j < N; j++ ) {
				for ( i = 0; i < M; i++ ) {
					ai = oA + (i * sa1) + (j * sa2);
					xr = Av[ ai ];
					xi = Av[ ai + 1 ];
					Av[ ai ] = mixed.rmulRe( mul, xr, xi );
					Av[ ai + 1 ] = mixed.rmulIm( mul, xr, xi );
				}
			}
		} else if ( itype === 1 ) {
			// Lower triangular
			for ( j = 0; j < N; j++ ) {
				for ( i = j; i < M; i++ ) {
					ai = oA + (i * sa1) + (j * sa2);
					xr = Av[ ai ];
					xi = Av[ ai + 1 ];
					Av[ ai ] = mixed.rmulRe( mul, xr, xi );
					Av[ ai + 1 ] = mixed.rmulIm( mul, xr, xi );
				}
			}
		} else if ( itype === 2 ) {
			// Upper triangular
			for ( j = 0; j < N; j++ ) {
				iMax = Math.min( j + 1, M );
				for ( i = 0; i < iMax; i++ ) {
					ai = oA + (i * sa1) + (j * sa2);
					xr = Av[ ai ];
					xi = Av[ ai + 1 ];
					Av[ ai ] = mixed.rmulRe( mul, xr, xi );
					Av[ ai + 1 ] = mixed.rmulIm( mul, xr, xi );
				}
			}
		} else if ( itype === 3 ) {
			// Upper Hessenberg
			for ( j = 0; j < N; j++ ) {
				iMax = Math.min( j + 2, M );
				for ( i = 0; i < iMax; i++ ) {
					ai = oA + (i * sa1) + (j * sa2);
					xr = Av[ ai ];
					xi = Av[ ai + 1 ];
					Av[ ai ] = mixed.rmulRe( mul, xr, xi );
					Av[ ai + 1 ] = mixed.rmulIm( mul, xr, xi );
				}
			}
		} else if ( itype === 4 ) {
			// Lower half of a symmetric band matrix
			k3 = kl + 1;
			k4 = N + 1;
			for ( j = 0; j < N; j++ ) {
				iMax = Math.min( k3, k4 - j - 1 );
				for ( i = 0; i < iMax; i++ ) {
					ai = oA + (i * sa1) + (j * sa2);
					xr = Av[ ai ];
					xi = Av[ ai + 1 ];
					Av[ ai ] = mixed.rmulRe( mul, xr, xi );
					Av[ ai + 1 ] = mixed.rmulIm( mul, xr, xi );
				}
			}
		} else if ( itype === 5 ) {
			// Upper half of a symmetric band matrix
			k1 = ku + 2;
			k3 = ku + 1;
			for ( j = 0; j < N; j++ ) {
				iMin = Math.max( k1 - j - 2, 0 );
				for ( i = iMin; i < k3; i++ ) {
					ai = oA + (i * sa1) + (j * sa2);
					xr = Av[ ai ];
					xi = Av[ ai + 1 ];
					Av[ ai ] = mixed.rmulRe( mul, xr, xi );
					Av[ ai + 1 ] = mixed.rmulIm( mul, xr, xi );
				}
			}
		} else if ( itype === 6 ) {
			// Band matrix
			k1 = kl + ku + 2;
			k2 = kl + 1;
			k3 = (2 * kl) + ku + 1;
			k4 = kl + ku + 1 + M;
			for ( j = 0; j < N; j++ ) {
				iMin = Math.max( k1 - j - 2, k2 - 1 );
				iMax = Math.min( k3, k4 - j - 1 );
				for ( i = iMin; i < iMax; i++ ) {
					ai = oA + (i * sa1) + (j * sa2);
					xr = Av[ ai ];
					xi = Av[ ai + 1 ];
					Av[ ai ] = mixed.rmulRe( mul, xr, xi );
					Av[ ai + 1 ] = mixed.rmulIm( mul, xr, xi );
				}
			}
		}
	}

	return 0;
}


// EXPORTS //

export default zlascl;

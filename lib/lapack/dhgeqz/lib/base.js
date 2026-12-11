/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, max-lines-per-function, function-paren-newline, function-call-argument-newline, no-mixed-operators, no-underscore-dangle, require-jsdoc, max-statements-per-line */

// MODULES //

import { maxnum, minnum } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import dlanhs from '../../dlanhs/lib/base.js';
import dlag2 from '../../dlag2/lib/base.js';
import dlapy2 from '../../dlapy2/lib/base.js';
import dlapy3 from '../../dlapy3/lib/base.js';
import dlarfg from '../../dlarfg/lib/base.js';
import dlartg from '../../dlartg/lib/base.js';
import dlaset from '../../dlaset/lib/base.js';
import dlasv2 from '../../dlasv2/lib/base.js';
import drot from '../../../blas/drot/lib/strided.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;
const HALF = 0.5; // eslint-disable-line no-unused-vars
const SAFETY = 100.0;

const SAFMIN = dlamch( 'safe-minimum' );
const SAFMAX = ONE / SAFMIN; // eslint-disable-line no-unused-vars
const ULP = dlamch( 'epsilon' ) * dlamch( 'base' );

const TAUBUF = new Float64Array( 1 );    // for dlarfg tau output
const ALPHABUF = new Float64Array( 1 );  // for dlarfg alpha in/out

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const C_OUT = new Float64Array( 1 );
const S_OUT = new Float64Array( 1 );
const R_CHECK_DEFLATION = new Float64Array( 1 );
const C_OUT_DO_LABEL70 = new Float64Array( 1 );
const S_OUT_DO_LABEL70 = new Float64Array( 1 );
const R_DO_LABEL70 = new Float64Array( 1 );
const SCALE1 = new Float64Array( 1 );
const SCALE2 = new Float64Array( 1 );
const WR1 = new Float64Array( 1 );
const WR2_OUT = new Float64Array( 1 );
const WI_OUT = new Float64Array( 1 );
const C_OUT_DO_REAL_SHIFT_QZSTEP = new Float64Array( 1 );
const S_OUT_DO_REAL_SHIFT_QZSTEP = new Float64Array( 1 );
const R_DO_REAL_SHIFT_QZSTEP = new Float64Array( 1 );
const SSMIN = new Float64Array( 1 );
const SSMAX = new Float64Array( 1 );
const SNR = new Float64Array( 1 );
const CSR = new Float64Array( 1 );
const SNL = new Float64Array( 1 );
const CSL = new Float64Array( 1 );
const SCALE1_DO2X2_BLOCK = new Float64Array( 1 );
const SCALE2_DO2X2_BLOCK = new Float64Array( 1 );
const WR1_DO2X2_BLOCK = new Float64Array( 1 );
const WR2_OUT_DO2X2_BLOCK = new Float64Array( 1 );
const WI_OUT_DO2X2_BLOCK = new Float64Array( 1 );
const C_OUT_DO_DOUBLE_SHIFT_QZSTEP = new Float64Array( 1 );
const S_OUT_DO_DOUBLE_SHIFT_QZSTEP = new Float64Array( 1 );
const R_DO_DOUBLE_SHIFT_QZSTEP = new Float64Array( 1 );


// MAIN //

/**
* Implements the QZ iteration for a Hessenberg-triangular matrix pair (H,T)
* computing generalized eigenvalues and optionally the generalized Schur form
* with orthogonal transformation matrices Q and Z.
*
* ## Notes
*
* -   `H` must be in upper Hessenberg form and `T` must be in upper triangular form.
*
* -   On exit, ALPHAR, ALPHAI, and BETA contain the generalized eigenvalues.
*     The eigenvalues are `(ALPHAR(j) + i*ALPHAI(j)) / BETA(j)`, j=0,...,N-1.
*
* -   INFO = 0 on success, INFO = j+1 if the j-th eigenvalue failed to converge,
*     INFO = N+1 or N+2 for unexpected failures.
*
* @private
* @param {('eigenvalues'|'schur')} job - `'eigenvalues'` or `'schur'`
* @param {('none'|'initialize'|'update')} compq - `'none'`, `'initialize'`, or `'update'`
* @param {('none'|'initialize'|'update')} compz - `'none'`, `'initialize'`, or `'update'`
* @param {NonNegativeInteger} N - order of the matrices H and T
* @param {integer} ilo - start index of balanced submatrix (1-based)
* @param {integer} ihi - end index of balanced submatrix (1-based)
* @param {Float64Array} H - upper Hessenberg matrix
* @param {integer} strideH1 - first dimension stride of H
* @param {integer} strideH2 - second dimension stride of H
* @param {NonNegativeInteger} offsetH - starting index for H
* @param {Float64Array} T - upper triangular matrix
* @param {integer} strideT1 - first dimension stride of T
* @param {integer} strideT2 - second dimension stride of T
* @param {NonNegativeInteger} offsetT - starting index for T
* @param {Float64Array} ALPHAR - real parts of generalized eigenvalues
* @param {integer} strideALPHAR - stride for ALPHAR
* @param {NonNegativeInteger} offsetALPHAR - starting index for ALPHAR
* @param {Float64Array} ALPHAI - imaginary parts of generalized eigenvalues
* @param {integer} strideALPHAI - stride for ALPHAI
* @param {NonNegativeInteger} offsetALPHAI - starting index for ALPHAI
* @param {Float64Array} BETA - scaling factors for eigenvalues
* @param {integer} strideBETA - stride for BETA
* @param {NonNegativeInteger} offsetBETA - starting index for BETA
* @param {Float64Array} Q - left Schur vectors
* @param {integer} strideQ1 - first dimension stride of Q
* @param {integer} strideQ2 - second dimension stride of Q
* @param {NonNegativeInteger} offsetQ - starting index for Q
* @param {Float64Array} Z - right Schur vectors
* @param {integer} strideZ1 - first dimension stride of Z
* @param {integer} strideZ2 - second dimension stride of Z
* @param {NonNegativeInteger} offsetZ - starting index for Z
* @param {Float64Array} WORK - workspace array
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {integer} info - 0 on success
*/
function dhgeqz( job, compq, compz, N, ilo, ihi, H, strideH1, strideH2, offsetH, T, strideT1, strideT2, offsetT, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, Q, strideQ1, strideQ2, offsetQ, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork ) {
	let istart, ilazro;
	/** @type {number} */
	let ifrstm;
	/** @type {number} */
	let ilastm;
	/** @type {boolean} */
	let ilschr;
	/** @type {number} */
	let ifirst;
	/** @type {number} */
	let eshift;
	/** @type {number} */
	let ascale;
	/** @type {number} */
	let bscale;
	let ilazr2, ilpivt, jiter, ad11l, ad21l, ad12l, ad22l;
	/** @type {number} */
	let ilast;
	/** @type {number} */
	let iiter;
	/** @type {number} */
	let maxit;
	let ad32l, temp2, tempr, tempi, scale, s1inv, done, info, ad11;
	/** @type {number} */
	let atol;
	/** @type {number} */
	let btol;
	let ad21, ad12, ad22, u12l, temp, c11r, c11i, c22r, c22i, wabs;
	/** @type {boolean} */
	let ilq;
	let u12, tau, wr2, a11, a12, a21, a22, b11, b22, c12, c21, szr, szi;
	/** @type {boolean} */
	let ilz;
	let sqr, sqi, a1r, a1i, a2r, a2i, b1r, b1i, b1a, b2r, b2i, b2a;
	/** @type {number} */
	let w11;
	/** @type {number} */
	let w12;
	let jch, t2, t3, v1, v2, v3, s2, wi, t1, cz, cq, an;
	/** @type {number} */
	let w21;
	/** @type {number} */
	let w22;
	/** @type {number} */
	let wr;
	/** @type {number} */
	let s1;
	let bn, cr, sr, cl, sl, u1, u2, vs, jc, jr, c, s, j;

	// Decode JOB
	if ( job === 'eigenvalues' ) {
		ilschr = false;
	} else {
		// 'schur'
		ilschr = true;
	}

	// Decode COMPQ
	if ( compq === 'none' ) {
		ilq = false;
	} else {
		// 'initialize' or 'update'
		ilq = true;
	}

	// Decode COMPZ
	if ( compz === 'none' ) {
		ilz = false;
	} else {
		// 'initialize' or 'update'
		ilz = true;
	}

	info = 0;

	// Quick return
	if ( N <= 0 ) {
		WORK[ offsetWork ] = 1.0;
		return info;
	}

	// Initialize Q to identity if requested
	if ( compq === 'initialize' ) {
		dlaset( 'all', N, N, ZERO, ONE, Q, strideQ1, strideQ2, offsetQ );
	}
	// Initialize Z to identity if requested
	if ( compz === 'initialize' ) {
		dlaset( 'all', N, N, ZERO, ONE, Z, strideZ1, strideZ2, offsetZ );
	}

	// Machine constants and norms
	// ILO and IHI are 1-based, as in the reference; index 0-based from here on
	ilo -= 1;
	ihi -= 1;
	const in_ = ihi - ilo + 1;
	const anorm = dlanhs( 'frobenius', in_, H, strideH1, strideH2, offsetH + ( ilo * strideH1 ) + ( ilo * strideH2 ), WORK, strideWork, offsetWork );
	const bnorm = dlanhs( 'frobenius', in_, T, strideT1, strideT2, offsetT + ( ilo * strideT1 ) + ( ilo * strideT2 ), WORK, strideWork, offsetWork );
	atol = maxnum( SAFMIN, ULP * anorm );
	btol = maxnum( SAFMIN, ULP * bnorm );
	ascale = ONE / maxnum( SAFMIN, anorm );
	bscale = ONE / maxnum( SAFMIN, bnorm );

	// Handle eigenvalues outside the active block [ILO..IHI]: columns IHI+1..N-1 (Fortran IHI+1..N)
	for ( j = ihi + 1; j < N; j++ ) {
		if ( T[ offsetT + ( j * strideT1 ) + ( j * strideT2 ) ] < ZERO ) {
			if ( ilschr ) {
				for ( jr = 0; jr <= j; jr++ ) {
					H[ offsetH + ( jr * strideH1 ) + ( j * strideH2 ) ] = -H[ offsetH + ( jr * strideH1 ) + ( j * strideH2 ) ];
					T[ offsetT + ( jr * strideT1 ) + ( j * strideT2 ) ] = -T[ offsetT + ( jr * strideT1 ) + ( j * strideT2 ) ];
				}
			} else {
				H[ offsetH + ( j * strideH1 ) + ( j * strideH2 ) ] = -H[ offsetH + ( j * strideH1 ) + ( j * strideH2 ) ];
				T[ offsetT + ( j * strideT1 ) + ( j * strideT2 ) ] = -T[ offsetT + ( j * strideT1 ) + ( j * strideT2 ) ];
			}
			if ( ilz ) {
				for ( jr = 0; jr < N; jr++ ) {
					Z[ offsetZ + ( jr * strideZ1 ) + ( j * strideZ2 ) ] = -Z[ offsetZ + ( jr * strideZ1 ) + ( j * strideZ2 ) ];
				}
			}
		}
		ALPHAR[ offsetALPHAR + ( j * strideALPHAR ) ] = H[ offsetH + ( j * strideH1 ) + ( j * strideH2 ) ];
		ALPHAI[ offsetALPHAI + ( j * strideALPHAI ) ] = ZERO;
		BETA[ offsetBETA + ( j * strideBETA ) ] = T[ offsetT + ( j * strideT1 ) + ( j * strideT2 ) ];
	}

	// If IHI < ILO, skip main iteration
	if ( ihi < ilo ) {
		// Handle eigenvalues below the active block (columns 0..ILO-1)
		info = handleLowEigenvalues( ilo, ilschr, ilz, N, H, strideH1, strideH2, offsetH, T, strideT1, strideT2, offsetT, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, Z, strideZ1, strideZ2, offsetZ );
		WORK[ offsetWork ] = N;
		return info;
	}

	// Set up iteration variables
	ilast = ihi;
	if ( ilschr ) {
		ifrstm = 0;
		ilastm = N - 1;
	} else {
		ifrstm = ilo;
		ilastm = ihi;
	}
	iiter = 0;
	eshift = ZERO;
	maxit = 30 * ( ihi - ilo + 1 );
	done = false;

	// Main QZ iteration loop
	for ( jiter = 0; jiter < maxit; jiter++ ) {
		// Check for deflation at bottom of active block
		// This corresponds to the check before label 80 and GOTO 80 logic
		if ( !checkDeflation() ) {
			// Non-convergence detected inside
			WORK[ offsetWork ] = N;
			return info;
		}
		if ( done ) {
			WORK[ offsetWork ] = N;
			return info;
		}
	}

	// If we fall through the loop, we didn't converge
	info = ilast + 1;
	WORK[ offsetWork ] = N;
	return info;

	// checkDeflation: handles GOTO logic within a single iteration. Returns true to continue, false for non-convergence.
	function checkDeflation() { // eslint-disable-line max-statements
		const cOut = C_OUT;
		const sOut = S_OUT;
		const r = R_CHECK_DEFLATION;
		let converged, found80;

		// Special-case: single eigenvalue at bottom
		if ( ilast === ilo ) {
			doLabel80();
			return true;
		}

		// Test whether H(ilast, ilast-1) is small enough to deflate
		if ( Math.abs( H[ offsetH + ( ilast * strideH1 ) + ( ( ilast - 1 ) * strideH2 ) ] ) <=
			maxnum( SAFMIN, ULP * ( Math.abs( H[ offsetH + ( ilast * strideH1 ) + ( ilast * strideH2 ) ] ) + Math.abs( H[ offsetH + ( ( ilast - 1 ) * strideH1 ) + ( ( ilast - 1 ) * strideH2 ) ] ) ) ) ) {
			H[ offsetH + ( ilast * strideH1 ) + ( ( ilast - 1 ) * strideH2 ) ] = ZERO;
			doLabel80();
			return true;
		}

		// Test whether T(ilast, ilast) is negligible
		if ( Math.abs( T[ offsetT + ( ilast * strideT1 ) + ( ilast * strideT2 ) ] ) <= btol ) {
			T[ offsetT + ( ilast * strideT1 ) + ( ilast * strideT2 ) ] = ZERO;
			doLabel70();
			return true;
		}

		// Scan from bottom to find deflation point (DO 60 loop)
		found80 = false;
		converged = false;
		ifirst = -1; // will be set if we find a start

		for ( j = ilast - 1; j >= ilo; j-- ) {
			// Test H(j, j-1)
			if ( j === ilo ) {
				ilazro = true;
			} else if ( Math.abs( H[ offsetH + ( j * strideH1 ) + ( ( j - 1 ) * strideH2 ) ] ) <=
				maxnum( SAFMIN, ULP * ( Math.abs( H[ offsetH + ( j * strideH1 ) + ( j * strideH2 ) ] ) + Math.abs( H[ offsetH + ( ( j - 1 ) * strideH1 ) + ( ( j - 1 ) * strideH2 ) ] ) ) ) ) {
				H[ offsetH + ( j * strideH1 ) + ( ( j - 1 ) * strideH2 ) ] = ZERO;
				ilazro = true;
			} else {
				ilazro = false;
			}

			// Test T(j, j)
			if ( Math.abs( T[ offsetT + ( j * strideT1 ) + ( j * strideT2 ) ] ) < btol ) {
				T[ offsetT + ( j * strideT1 ) + ( j * strideT2 ) ] = ZERO;

				// Check ilazr2 condition
				ilazr2 = false;
				if ( !ilazro ) {
					temp = Math.abs( H[ offsetH + ( j * strideH1 ) + ( ( j - 1 ) * strideH2 ) ] );
					temp2 = Math.abs( H[ offsetH + ( j * strideH1 ) + ( j * strideH2 ) ] );
					tempr = maxnum( temp, temp2 );
					if ( tempr < ONE && tempr !== ZERO ) {
						temp /= tempr;
						temp2 /= tempr;
					}
					if ( temp * ( ascale * Math.abs( H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( j * strideH2 ) ] ) ) <= temp2 * ( ascale * atol ) ) {
						ilazr2 = true;
					}
				}

				if ( ilazro || ilazr2 ) {
					// Chase zero T diagonal from top (DO 40 loop)
					for ( jch = j; jch < ilast; jch++ ) {
						temp = H[ offsetH + ( jch * strideH1 ) + ( jch * strideH2 ) ];
						dlartg( temp, H[ offsetH + ( ( jch + 1 ) * strideH1 ) + ( jch * strideH2 ) ], cOut, sOut, r );
						c = cOut[ 0 ];
						s = sOut[ 0 ];
						H[ offsetH + ( jch * strideH1 ) + ( jch * strideH2 ) ] = r[ 0 ];
						H[ offsetH + ( ( jch + 1 ) * strideH1 ) + ( jch * strideH2 ) ] = ZERO;
						drot( ilastm - jch, H, strideH2, offsetH + ( jch * strideH1 ) + ( ( jch + 1 ) * strideH2 ), H, strideH2, offsetH + ( ( jch + 1 ) * strideH1 ) + ( ( jch + 1 ) * strideH2 ), c, s );
						drot( ilastm - jch, T, strideT2, offsetT + ( jch * strideT1 ) + ( ( jch + 1 ) * strideT2 ), T, strideT2, offsetT + ( ( jch + 1 ) * strideT1 ) + ( ( jch + 1 ) * strideT2 ), c, s );
						if ( ilq ) {
							drot( N, Q, strideQ1, offsetQ + ( jch * strideQ2 ), Q, strideQ1, offsetQ + ( ( jch + 1 ) * strideQ2 ), c, s );
						}
						if ( ilazr2 ) {
							H[ offsetH + ( jch * strideH1 ) + ( ( jch - 1 ) * strideH2 ) ] = H[ offsetH + ( jch * strideH1 ) + ( ( jch - 1 ) * strideH2 ) ] * c;
						}
						ilazr2 = false;
						if ( Math.abs( T[ offsetT + ( ( jch + 1 ) * strideT1 ) + ( ( jch + 1 ) * strideT2 ) ] ) >= btol ) {
							if ( jch + 1 >= ilast ) {
								found80 = true;
								break;
							}
							ifirst = jch + 1;
							converged = true;
							break;
						}
						T[ offsetT + ( ( jch + 1 ) * strideT1 ) + ( ( jch + 1 ) * strideT2 ) ] = ZERO;
					}
					if ( found80 ) {
						doLabel80();
						return true;
					}
					if ( converged ) {
						break; // break out of DO 60 to go to label 110
					}
					// If we completed the DO 40 loop without breaking, go to label 70
					doLabel70();
					return true;
				}

				// Chase zero T diagonal from bottom (DO 50 loop)
				for ( jch = j; jch < ilast; jch++ ) {
					temp = T[ offsetT + ( jch * strideT1 ) + ( ( jch + 1 ) * strideT2 ) ];
					dlartg( temp, T[ offsetT + ( ( jch + 1 ) * strideT1 ) + ( ( jch + 1 ) * strideT2 ) ], cOut, sOut, r );
					c = cOut[ 0 ];
					s = sOut[ 0 ];
					T[ offsetT + ( jch * strideT1 ) + ( ( jch + 1 ) * strideT2 ) ] = r[ 0 ];
					T[ offsetT + ( ( jch + 1 ) * strideT1 ) + ( ( jch + 1 ) * strideT2 ) ] = ZERO;
					if ( jch < ilastm - 1 ) {
						drot( ilastm - jch - 1, T, strideT2, offsetT + ( jch * strideT1 ) + ( ( jch + 2 ) * strideT2 ), T, strideT2, offsetT + ( ( jch + 1 ) * strideT1 ) + ( ( jch + 2 ) * strideT2 ), c, s );
					}
					drot( ilastm - jch + 2, H, strideH2, offsetH + ( jch * strideH1 ) + ( ( jch - 1 ) * strideH2 ), H, strideH2, offsetH + ( ( jch + 1 ) * strideH1 ) + ( ( jch - 1 ) * strideH2 ), c, s );
					if ( ilq ) {
						drot( N, Q, strideQ1, offsetQ + ( jch * strideQ2 ), Q, strideQ1, offsetQ + ( ( jch + 1 ) * strideQ2 ), c, s );
					}
					temp = H[ offsetH + ( ( jch + 1 ) * strideH1 ) + ( jch * strideH2 ) ];
					dlartg( temp, H[ offsetH + ( ( jch + 1 ) * strideH1 ) + ( ( jch - 1 ) * strideH2 ) ], cOut, sOut, r );
					c = cOut[ 0 ];
					s = sOut[ 0 ];
					H[ offsetH + ( ( jch + 1 ) * strideH1 ) + ( jch * strideH2 ) ] = r[ 0 ];
					H[ offsetH + ( ( jch + 1 ) * strideH1 ) + ( ( jch - 1 ) * strideH2 ) ] = ZERO;
					drot( jch + 1 - ifrstm, H, strideH1, offsetH + ( ifrstm * strideH1 ) + ( jch * strideH2 ), H, strideH1, offsetH + ( ifrstm * strideH1 ) + ( ( jch - 1 ) * strideH2 ), c, s );
					drot( jch - ifrstm, T, strideT1, offsetT + ( ifrstm * strideT1 ) + ( jch * strideT2 ), T, strideT1, offsetT + ( ifrstm * strideT1 ) + ( ( jch - 1 ) * strideT2 ), c, s );
					if ( ilz ) {
						drot( N, Z, strideZ1, offsetZ + ( jch * strideZ2 ), Z, strideZ1, offsetZ + ( ( jch - 1 ) * strideZ2 ), c, s );
					}
				}
				doLabel70();
				return true;
			} if ( ilazro ) {
				// H(j,j-1) is zero but T(j,j) is nonzero -> found start
				ifirst = j;
				converged = true;
				break;
			}
		} // end DO 60

		if ( !converged ) {
			// Fell through DO 60 without finding a start -> non-convergence
			info = N + 1;
			return false; // signal: stop outer loop
		}

		// Label 110: begin QZ step
		doLabel110();
		return true;
	}

	// Label 70: Bumping into zero T diagonal — apply from right
	function doLabel70() {
		const cOut = C_OUT_DO_LABEL70;
		const sOut = S_OUT_DO_LABEL70;
		const r = R_DO_LABEL70;
		temp = H[ offsetH + ( ilast * strideH1 ) + ( ilast * strideH2 ) ];
		dlartg( temp, H[ offsetH + ( ilast * strideH1 ) + ( ( ilast - 1 ) * strideH2 ) ], cOut, sOut, r );
		c = cOut[ 0 ];
		s = sOut[ 0 ];
		H[ offsetH + ( ilast * strideH1 ) + ( ilast * strideH2 ) ] = r[ 0 ];
		H[ offsetH + ( ilast * strideH1 ) + ( ( ilast - 1 ) * strideH2 ) ] = ZERO;
		drot( ilast - ifrstm, H, strideH1, offsetH + ( ifrstm * strideH1 ) + ( ilast * strideH2 ), H, strideH1, offsetH + ( ifrstm * strideH1 ) + ( ( ilast - 1 ) * strideH2 ), c, s );
		drot( ilast - ifrstm, T, strideT1, offsetT + ( ifrstm * strideT1 ) + ( ilast * strideT2 ), T, strideT1, offsetT + ( ifrstm * strideT1 ) + ( ( ilast - 1 ) * strideT2 ), c, s );
		if ( ilz ) {
			drot( N, Z, strideZ1, offsetZ + ( ilast * strideZ2 ), Z, strideZ1, offsetZ + ( ( ilast - 1 ) * strideZ2 ), c, s );
		}
		doLabel80();
	}

	// Label 80: Real eigenvalue deflation at ilast
	function doLabel80() {
		if ( T[ offsetT + ( ilast * strideT1 ) + ( ilast * strideT2 ) ] < ZERO ) {
			if ( ilschr ) {
				for ( j = ifrstm; j <= ilast; j++ ) {
					H[ offsetH + ( j * strideH1 ) + ( ilast * strideH2 ) ] = -H[ offsetH + ( j * strideH1 ) + ( ilast * strideH2 ) ];
					T[ offsetT + ( j * strideT1 ) + ( ilast * strideT2 ) ] = -T[ offsetT + ( j * strideT1 ) + ( ilast * strideT2 ) ];
				}
			} else {
				H[ offsetH + ( ilast * strideH1 ) + ( ilast * strideH2 ) ] = -H[ offsetH + ( ilast * strideH1 ) + ( ilast * strideH2 ) ];
				T[ offsetT + ( ilast * strideT1 ) + ( ilast * strideT2 ) ] = -T[ offsetT + ( ilast * strideT1 ) + ( ilast * strideT2 ) ];
			}
			if ( ilz ) {
				for ( j = 0; j < N; j++ ) {
					Z[ offsetZ + ( j * strideZ1 ) + ( ilast * strideZ2 ) ] = -Z[ offsetZ + ( j * strideZ1 ) + ( ilast * strideZ2 ) ];
				}
			}
		}
		ALPHAR[ offsetALPHAR + ( ilast * strideALPHAR ) ] = H[ offsetH + ( ilast * strideH1 ) + ( ilast * strideH2 ) ];
		ALPHAI[ offsetALPHAI + ( ilast * strideALPHAI ) ] = ZERO;
		BETA[ offsetBETA + ( ilast * strideBETA ) ] = T[ offsetT + ( ilast * strideT1 ) + ( ilast * strideT2 ) ];

		// Shrink active block
		ilast -= 1;
		if ( ilast < ilo ) {
			// All eigenvalues found — go to label 380
			info = handleLowEigenvalues( ilo, ilschr, ilz, N, H, strideH1, strideH2, offsetH, T, strideT1, strideT2, offsetT, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, Z, strideZ1, strideZ2, offsetZ );
			done = true;
			return; // signal: done
		}

		// Reset iteration counter
		iiter = 0;
		eshift = ZERO;
		if ( !ilschr ) {
			ilastm = ilast;
			if ( ifrstm > ilast ) {
				ifrstm = ilo;
			}
		}
		// Label 350: continue to next iteration
	}

	// Label 110: QZ step
	function doLabel110() { // eslint-disable-line max-statements
		const scale1 = SCALE1;
		const scale2 = SCALE2;
		scale2[ 0 ] = 0.0;
		const wr1 = WR1;
		const wr2Out = WR2_OUT;
		const wiOut = WI_OUT;
		iiter += 1;
		if ( !ilschr ) {
			ifrstm = ifirst;
		}

		// Every 10th iteration: use ad-hoc shift
		if ( ( iiter % 10 ) === 0 ) {
			if ( ( maxit * SAFMIN ) * Math.abs( H[ offsetH + ( ilast * strideH1 ) + ( ( ilast - 1 ) * strideH2 ) ] ) <
				Math.abs( T[ offsetT + ( ( ilast - 1 ) * strideT1 ) + ( ( ilast - 1 ) * strideT2 ) ] ) ) {
				eshift = H[ offsetH + ( ilast * strideH1 ) + ( ( ilast - 1 ) * strideH2 ) ] /
					T[ offsetT + ( ( ilast - 1 ) * strideT1 ) + ( ( ilast - 1 ) * strideT2 ) ];
			} else {
				eshift += ONE / ( SAFMIN * maxit );
			}
			s1 = ONE;
			wr = eshift;

			doRealShiftQZStep();
		} else {
			// Wilkinson shift from bottom 2x2 block
			dlag2( H, strideH1, strideH2, offsetH + ( ( ilast - 1 ) * strideH1 ) + ( ( ilast - 1 ) * strideH2 ), T, strideT1, strideT2, offsetT + ( ( ilast - 1 ) * strideT1 ) + ( ( ilast - 1 ) * strideT2 ), SAFMIN * SAFETY, scale1, scale2, wr1, wr2Out, wiOut );
			s1 = scale1[ 0 ];
			s2 = scale2[ 0 ];
			wr = wr1[ 0 ];
			wr2 = wr2Out[ 0 ];
			wi = wiOut[ 0 ];

			// Pick the shift closest to the bottom element
			if ( Math.abs( ( wr / s1 ) * T[ offsetT + ( ilast * strideT1 ) + ( ilast * strideT2 ) ] - H[ offsetH + ( ilast * strideH1 ) + ( ilast * strideH2 ) ] ) >
				Math.abs( ( wr2 / s2 ) * T[ offsetT + ( ilast * strideT1 ) + ( ilast * strideT2 ) ] - H[ offsetH + ( ilast * strideH1 ) + ( ilast * strideH2 ) ] ) ) {
				temp = wr;
				wr = wr2;
				wr2 = temp;
				temp = s1;
				s1 = s2;
				s2 = temp;
			}
			temp = maxnum( s1, SAFMIN * maxnum( maxnum( ONE, Math.abs( wr ) ), Math.abs( wi ) ) );
			if ( wi !== ZERO ) {
				// Complex eigenvalues: go to label 200
				doComplexShift();
				return;
			}

			doRealShiftQZStep();
		}
	}

	// Real single-shift QZ step (label 120-190)
	function doRealShiftQZStep() { // eslint-disable-line max-statements
		const cOut = C_OUT_DO_REAL_SHIFT_QZSTEP;
		const sOut = S_OUT_DO_REAL_SHIFT_QZSTEP;
		const r = R_DO_REAL_SHIFT_QZSTEP;
		// Scale
		temp = minnum( ascale, ONE ) * ( HALF * SAFMAX );
		if ( s1 > temp ) {
			scale = temp / s1;
		} else {
			scale = ONE;
		}
		temp = minnum( bscale, ONE ) * ( HALF * SAFMAX );
		if ( Math.abs( wr ) > temp ) {
			scale = minnum( scale, temp / Math.abs( wr ) );
		}
		s1 = scale * s1;
		wr = scale * wr;

		// Look for a start point in the subdiagonal (DO 120 loop)
		istart = ifirst;
		for ( j = ilast - 1; j >= ifirst + 1; j-- ) {
			temp = Math.abs( s1 * H[ offsetH + ( j * strideH1 ) + ( ( j - 1 ) * strideH2 ) ] );
			temp2 = Math.abs( s1 * H[ offsetH + ( j * strideH1 ) + ( j * strideH2 ) ] - wr * T[ offsetT + ( j * strideT1 ) + ( j * strideT2 ) ] );
			tempr = maxnum( temp, temp2 );
			if ( tempr < ONE && tempr !== ZERO ) {
				temp /= tempr;
				temp2 /= tempr;
			}
			if ( Math.abs( ( ascale * H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( j * strideH2 ) ] ) * temp ) <=
				( ascale * atol ) * temp2 ) {
				istart = j;
				break;
			}
		}

		// Label 130: Compute initial rotations
		temp = s1 * H[ offsetH + ( istart * strideH1 ) + ( istart * strideH2 ) ] - wr * T[ offsetT + ( istart * strideT1 ) + ( istart * strideT2 ) ];
		temp2 = s1 * H[ offsetH + ( ( istart + 1 ) * strideH1 ) + ( istart * strideH2 ) ];
		dlartg( temp, temp2, cOut, sOut, r );
		c = cOut[ 0 ];
		s = sOut[ 0 ];

		// DO 190 loop: single-shift QZ step
		for ( j = istart; j < ilast; j++ ) {
			if ( j > istart ) {
				temp = H[ offsetH + ( j * strideH1 ) + ( ( j - 1 ) * strideH2 ) ];
				dlartg( temp, H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( ( j - 1 ) * strideH2 ) ], cOut, sOut, r );
				c = cOut[ 0 ];
				s = sOut[ 0 ];
				H[ offsetH + ( j * strideH1 ) + ( ( j - 1 ) * strideH2 ) ] = r[ 0 ];
				H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( ( j - 1 ) * strideH2 ) ] = ZERO;
			}

			// Apply from left to H and T rows j, j+1 for columns j..ilastm (DO 140)
			for ( jc = j; jc <= ilastm; jc++ ) {
				temp = ( c * H[ offsetH + ( j * strideH1 ) + ( jc * strideH2 ) ] ) + ( s * H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( jc * strideH2 ) ] );
				H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( jc * strideH2 ) ] = ( -s * H[ offsetH + ( j * strideH1 ) + ( jc * strideH2 ) ] ) + ( c * H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( jc * strideH2 ) ] );
				H[ offsetH + ( j * strideH1 ) + ( jc * strideH2 ) ] = temp;
				temp2 = ( c * T[ offsetT + ( j * strideT1 ) + ( jc * strideT2 ) ] ) + ( s * T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( jc * strideT2 ) ] );
				T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( jc * strideT2 ) ] = ( -s * T[ offsetT + ( j * strideT1 ) + ( jc * strideT2 ) ] ) + ( c * T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( jc * strideT2 ) ] );
				T[ offsetT + ( j * strideT1 ) + ( jc * strideT2 ) ] = temp2;
			}
			if ( ilq ) {
				// Apply from right to Q columns j, j+1 (DO 150)
				for ( jr = 0; jr < N; jr++ ) {
					temp = ( c * Q[ offsetQ + ( jr * strideQ1 ) + ( j * strideQ2 ) ] ) + ( s * Q[ offsetQ + ( jr * strideQ1 ) + ( ( j + 1 ) * strideQ2 ) ] );
					Q[ offsetQ + ( jr * strideQ1 ) + ( ( j + 1 ) * strideQ2 ) ] = ( -s * Q[ offsetQ + ( jr * strideQ1 ) + ( j * strideQ2 ) ] ) + ( c * Q[ offsetQ + ( jr * strideQ1 ) + ( ( j + 1 ) * strideQ2 ) ] );
					Q[ offsetQ + ( jr * strideQ1 ) + ( j * strideQ2 ) ] = temp;
				}
			}

			// Compute right Givens rotation to zero T(j+1, j)
			temp = T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( ( j + 1 ) * strideT2 ) ];
			dlartg( temp, T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( j * strideT2 ) ], cOut, sOut, r );
			c = cOut[ 0 ];
			s = sOut[ 0 ];
			T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( ( j + 1 ) * strideT2 ) ] = r[ 0 ];
			T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( j * strideT2 ) ] = ZERO;

			// Apply from right to H rows ifrstm..min(j+2, ilast) (DO 160)
			for ( jr = ifrstm; jr <= Math.min( j + 2, ilast ); jr++ ) {
				temp = ( c * H[ offsetH + ( jr * strideH1 ) + ( ( j + 1 ) * strideH2 ) ] ) + ( s * H[ offsetH + ( jr * strideH1 ) + ( j * strideH2 ) ] );
				H[ offsetH + ( jr * strideH1 ) + ( j * strideH2 ) ] = ( -s * H[ offsetH + ( jr * strideH1 ) + ( ( j + 1 ) * strideH2 ) ] ) + ( c * H[ offsetH + ( jr * strideH1 ) + ( j * strideH2 ) ] );
				H[ offsetH + ( jr * strideH1 ) + ( ( j + 1 ) * strideH2 ) ] = temp;
			}
			// Apply from right to T rows ifrstm..j (DO 170)
			for ( jr = ifrstm; jr <= j; jr++ ) {
				temp = ( c * T[ offsetT + ( jr * strideT1 ) + ( ( j + 1 ) * strideT2 ) ] ) + ( s * T[ offsetT + ( jr * strideT1 ) + ( j * strideT2 ) ] );
				T[ offsetT + ( jr * strideT1 ) + ( j * strideT2 ) ] = ( -s * T[ offsetT + ( jr * strideT1 ) + ( ( j + 1 ) * strideT2 ) ] ) + ( c * T[ offsetT + ( jr * strideT1 ) + ( j * strideT2 ) ] );
				T[ offsetT + ( jr * strideT1 ) + ( ( j + 1 ) * strideT2 ) ] = temp;
			}
			if ( ilz ) {
				// Apply from right to Z (DO 180)
				for ( jr = 0; jr < N; jr++ ) {
					temp = ( c * Z[ offsetZ + ( jr * strideZ1 ) + ( ( j + 1 ) * strideZ2 ) ] ) + ( s * Z[ offsetZ + ( jr * strideZ1 ) + ( j * strideZ2 ) ] );
					Z[ offsetZ + ( jr * strideZ1 ) + ( j * strideZ2 ) ] = ( -s * Z[ offsetZ + ( jr * strideZ1 ) + ( ( j + 1 ) * strideZ2 ) ] ) + ( c * Z[ offsetZ + ( jr * strideZ1 ) + ( j * strideZ2 ) ] );
					Z[ offsetZ + ( jr * strideZ1 ) + ( ( j + 1 ) * strideZ2 ) ] = temp;
				}
			}
		}
		// Label 350: continue to next iteration
	}

	// Label 200: Complex eigenvalue shift (double-shift for 2x2 block or implicit double shift for larger blocks)
	function doComplexShift() { // eslint-disable-line max-statements
		if ( ifirst + 1 === ilast ) {
			// 2x2 block: compute eigenvalues directly
			do2x2Block();
		} else {
			// Larger block: implicit double shift QZ step
			doDoubleShiftQZStep();
		}
	}

	// 2x2 block eigenvalue extraction (label 200, IFIRST+1==ILAST case)
	function do2x2Block() { // eslint-disable-line max-statements
		const ssmin = SSMIN;
		ssmin[ 0 ] = 0.0;
		const ssmax = SSMAX;
		ssmax[ 0 ] = 0.0;
		const snr = SNR;
		const csr = CSR;
		const snl = SNL;
		const csl = CSL;
		const scale1 = SCALE1_DO2X2_BLOCK;
		const scale2 = SCALE2_DO2X2_BLOCK;
		scale2[ 0 ] = 0.0;
		const wr1 = WR1_DO2X2_BLOCK;
		const wr2Out = WR2_OUT_DO2X2_BLOCK;
		const wiOut = WI_OUT_DO2X2_BLOCK;
		// Compute SVD of T(ilast-1:ilast, ilast-1:ilast)
		dlasv2( T[ offsetT + ( ( ilast - 1 ) * strideT1 ) + ( ( ilast - 1 ) * strideT2 ) ], T[ offsetT + ( ( ilast - 1 ) * strideT1 ) + ( ilast * strideT2 ) ], T[ offsetT + ( ilast * strideT1 ) + ( ilast * strideT2 ) ], ssmin, ssmax, snr, csr, snl, csl );
		b22 = ssmin[ 0 ];
		b11 = ssmax[ 0 ];
		sr = snr[ 0 ];
		cr = csr[ 0 ];
		sl = snl[ 0 ];
		cl = csl[ 0 ];

		if ( b11 < ZERO ) {
			cr = -cr;
			sr = -sr;
			b11 = -b11;
			b22 = -b22;
		}

		// Apply rotations
		drot( ilastm + 1 - ifirst, H, strideH2, offsetH + ( ( ilast - 1 ) * strideH1 ) + ( ( ilast - 1 ) * strideH2 ), H, strideH2, offsetH + ( ilast * strideH1 ) + ( ( ilast - 1 ) * strideH2 ), cl, sl );
		drot( ilast + 1 - ifrstm, H, strideH1, offsetH + ( ifrstm * strideH1 ) + ( ( ilast - 1 ) * strideH2 ), H, strideH1, offsetH + ( ifrstm * strideH1 ) + ( ilast * strideH2 ), cr, sr );

		if ( ilast < ilastm ) {
			drot( ilastm - ilast, T, strideT2, offsetT + ( ( ilast - 1 ) * strideT1 ) + ( ( ilast + 1 ) * strideT2 ), T, strideT2, offsetT + ( ilast * strideT1 ) + ( ( ilast + 1 ) * strideT2 ), cl, sl );
		}
		if ( ifrstm < ilast - 1 ) {
			drot( ifirst - ifrstm, T, strideT1, offsetT + ( ifrstm * strideT1 ) + ( ( ilast - 1 ) * strideT2 ), T, strideT1, offsetT + ( ifrstm * strideT1 ) + ( ilast * strideT2 ), cr, sr );
		}

		if ( ilq ) {
			drot( N, Q, strideQ1, offsetQ + ( ( ilast - 1 ) * strideQ2 ), Q, strideQ1, offsetQ + ( ilast * strideQ2 ), cl, sl );
		}
		if ( ilz ) {
			drot( N, Z, strideZ1, offsetZ + ( ( ilast - 1 ) * strideZ2 ), Z, strideZ1, offsetZ + ( ilast * strideZ2 ), cr, sr );
		}

		T[ offsetT + ( ( ilast - 1 ) * strideT1 ) + ( ( ilast - 1 ) * strideT2 ) ] = b11;
		T[ offsetT + ( ( ilast - 1 ) * strideT1 ) + ( ilast * strideT2 ) ] = ZERO;
		T[ offsetT + ( ilast * strideT1 ) + ( ( ilast - 1 ) * strideT2 ) ] = ZERO;
		T[ offsetT + ( ilast * strideT1 ) + ( ilast * strideT2 ) ] = b22;

		// Ensure positive diagonal of T
		if ( b22 < ZERO ) {
			for ( j = ifrstm; j <= ilast; j++ ) {
				H[ offsetH + ( j * strideH1 ) + ( ilast * strideH2 ) ] = -H[ offsetH + ( j * strideH1 ) + ( ilast * strideH2 ) ];
				T[ offsetT + ( j * strideT1 ) + ( ilast * strideT2 ) ] = -T[ offsetT + ( j * strideT1 ) + ( ilast * strideT2 ) ];
			}
			if ( ilz ) {
				for ( j = 0; j < N; j++ ) {
					Z[ offsetZ + ( j * strideZ1 ) + ( ilast * strideZ2 ) ] = -Z[ offsetZ + ( j * strideZ1 ) + ( ilast * strideZ2 ) ];
				}
			}
			b22 = -b22;
		}

		// Compute eigenvalues of the 2x2 block
		dlag2( H, strideH1, strideH2, offsetH + ( ( ilast - 1 ) * strideH1 ) + ( ( ilast - 1 ) * strideH2 ), T, strideT1, strideT2, offsetT + ( ( ilast - 1 ) * strideT1 ) + ( ( ilast - 1 ) * strideT2 ), SAFMIN * SAFETY, scale1, scale2, wr1, wr2Out, wiOut );
		s1 = scale1[ 0 ];
		temp = scale2[ 0 ];
		wr = wr1[ 0 ];
		temp2 = wr2Out[ 0 ];
		wi = wiOut[ 0 ];

		// If the eigenvalues are real, we need to go back to label 350
		if ( wi === ZERO ) {
			// Label 350: continue
			return;
		}
		s1inv = ONE / s1;

		// Compute the complex Schur form
		a11 = H[ offsetH + ( ( ilast - 1 ) * strideH1 ) + ( ( ilast - 1 ) * strideH2 ) ];
		a21 = H[ offsetH + ( ilast * strideH1 ) + ( ( ilast - 1 ) * strideH2 ) ];
		a12 = H[ offsetH + ( ( ilast - 1 ) * strideH1 ) + ( ilast * strideH2 ) ];
		a22 = H[ offsetH + ( ilast * strideH1 ) + ( ilast * strideH2 ) ];

		c11r = ( s1 * a11 ) - ( wr * b11 );
		c11i = -( wi * b11 );
		c12 = s1 * a12;
		c21 = s1 * a21;
		c22r = ( s1 * a22 ) - ( wr * b22 );
		c22i = -( wi * b22 );

		if ( Math.abs( c11r ) + Math.abs( c11i ) + Math.abs( c12 ) > Math.abs( c21 ) + Math.abs( c22r ) + Math.abs( c22i ) ) {
			t1 = dlapy3( c12, c11r, c11i );
			cz = c12 / t1;
			szr = -c11r / t1;
			szi = -c11i / t1;
		} else {
			cz = dlapy2( c22r, c22i );
			if ( cz <= SAFMIN ) {
				cz = ZERO;
				szr = ONE;
				szi = ZERO;
			} else {
				tempr = c22r / cz;
				tempi = c22i / cz;
				t1 = dlapy2( cz, c21 );
				cz /= t1;
				szr = -( c21 * tempr ) / t1;
				szi = ( c21 * tempi ) / t1;
			}
		}

		// Compute CQ, SQR, SQI
		an = Math.abs( a11 ) + Math.abs( a12 ) + Math.abs( a21 ) + Math.abs( a22 );
		bn = Math.abs( b11 ) + Math.abs( b22 );
		wabs = Math.abs( wr ) + Math.abs( wi );
		if ( s1 * an > wabs * bn ) {
			cq = cz * b11;
			sqr = szr * b22;
			sqi = -szi * b22;
		} else {
			a1r = ( cz * a11 ) + ( szr * a12 );
			a1i = szi * a12;
			a2r = ( cz * a21 ) + ( szr * a22 );
			a2i = szi * a22;
			cq = dlapy2( a1r, a1i );
			if ( cq <= SAFMIN ) {
				cq = ZERO;
				sqr = ONE;
				sqi = ZERO;
			} else {
				tempr = a1r / cq;
				tempi = a1i / cq;
				sqr = ( tempr * a2r ) + ( tempi * a2i );
				sqi = ( tempi * a2r ) - ( tempr * a2i );
			}
		}
		t1 = dlapy3( cq, sqr, sqi );
		cq /= t1;
		sqr /= t1;
		sqi /= t1;

		// Compute BETA and ALPHA for the two eigenvalues
		tempr = ( sqr * szr ) - ( sqi * szi );
		tempi = ( sqr * szi ) + ( sqi * szr );
		b1r = ( cq * cz * b11 ) + ( tempr * b22 );
		b1i = tempi * b22;
		b1a = dlapy2( b1r, b1i );
		b2r = ( cq * cz * b22 ) + ( tempr * b11 );
		b2i = -tempi * b11;
		b2a = dlapy2( b2r, b2i );

		BETA[ offsetBETA + ( ( ilast - 1 ) * strideBETA ) ] = b1a;
		BETA[ offsetBETA + ( ilast * strideBETA ) ] = b2a;
		ALPHAR[ offsetALPHAR + ( ( ilast - 1 ) * strideALPHAR ) ] = ( wr * b1a ) * s1inv;
		ALPHAI[ offsetALPHAI + ( ( ilast - 1 ) * strideALPHAI ) ] = ( wi * b1a ) * s1inv;
		ALPHAR[ offsetALPHAR + ( ilast * strideALPHAR ) ] = ( wr * b2a ) * s1inv;
		ALPHAI[ offsetALPHAI + ( ilast * strideALPHAI ) ] = -( wi * b2a ) * s1inv;

		// Deflate by 2
		ilast = ifirst - 1;
		if ( ilast < ilo ) {
			// All eigenvalues found — go to label 380
			info = handleLowEigenvalues( ilo, ilschr, ilz, N, H, strideH1, strideH2, offsetH, T, strideT1, strideT2, offsetT, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, Z, strideZ1, strideZ2, offsetZ );
			done = true;
			return;
		}

		// Reset iteration counter
		iiter = 0;
		eshift = ZERO;
		if ( !ilschr ) {
			ilastm = ilast;
			if ( ifrstm > ilast ) {
				ifrstm = ilo;
			}
		}
		// Label 350: continue
	}

	// Implicit double shift QZ step (label 200, larger block case)
	function doDoubleShiftQZStep() { // eslint-disable-line max-statements
		const cOut = C_OUT_DO_DOUBLE_SHIFT_QZSTEP;
		const sOut = S_OUT_DO_DOUBLE_SHIFT_QZSTEP;
		const r = R_DO_DOUBLE_SHIFT_QZSTEP;
		// Compute shift vector from bottom 2x2 block
		ad11 = ( ascale * H[ offsetH + ( ( ilast - 1 ) * strideH1 ) + ( ( ilast - 1 ) * strideH2 ) ] ) / ( bscale * T[ offsetT + ( ( ilast - 1 ) * strideT1 ) + ( ( ilast - 1 ) * strideT2 ) ] );
		ad21 = ( ascale * H[ offsetH + ( ilast * strideH1 ) + ( ( ilast - 1 ) * strideH2 ) ] ) / ( bscale * T[ offsetT + ( ( ilast - 1 ) * strideT1 ) + ( ( ilast - 1 ) * strideT2 ) ] );
		ad12 = ( ascale * H[ offsetH + ( ( ilast - 1 ) * strideH1 ) + ( ilast * strideH2 ) ] ) / ( bscale * T[ offsetT + ( ilast * strideT1 ) + ( ilast * strideT2 ) ] );
		ad22 = ( ascale * H[ offsetH + ( ilast * strideH1 ) + ( ilast * strideH2 ) ] ) / ( bscale * T[ offsetT + ( ilast * strideT1 ) + ( ilast * strideT2 ) ] );
		u12 = T[ offsetT + ( ( ilast - 1 ) * strideT1 ) + ( ilast * strideT2 ) ] / T[ offsetT + ( ilast * strideT1 ) + ( ilast * strideT2 ) ];
		ad11l = ( ascale * H[ offsetH + ( ifirst * strideH1 ) + ( ifirst * strideH2 ) ] ) / ( bscale * T[ offsetT + ( ifirst * strideT1 ) + ( ifirst * strideT2 ) ] );
		ad21l = ( ascale * H[ offsetH + ( ( ifirst + 1 ) * strideH1 ) + ( ifirst * strideH2 ) ] ) / ( bscale * T[ offsetT + ( ifirst * strideT1 ) + ( ifirst * strideT2 ) ] );
		ad12l = ( ascale * H[ offsetH + ( ifirst * strideH1 ) + ( ( ifirst + 1 ) * strideH2 ) ] ) / ( bscale * T[ offsetT + ( ( ifirst + 1 ) * strideT1 ) + ( ( ifirst + 1 ) * strideT2 ) ] );
		ad22l = ( ascale * H[ offsetH + ( ( ifirst + 1 ) * strideH1 ) + ( ( ifirst + 1 ) * strideH2 ) ] ) / ( bscale * T[ offsetT + ( ( ifirst + 1 ) * strideT1 ) + ( ( ifirst + 1 ) * strideT2 ) ] );
		ad32l = ( ascale * H[ offsetH + ( ( ifirst + 2 ) * strideH1 ) + ( ( ifirst + 1 ) * strideH2 ) ] ) / ( bscale * T[ offsetT + ( ( ifirst + 1 ) * strideT1 ) + ( ( ifirst + 1 ) * strideT2 ) ] );
		u12l = T[ offsetT + ( ifirst * strideT1 ) + ( ( ifirst + 1 ) * strideT2 ) ] / T[ offsetT + ( ( ifirst + 1 ) * strideT1 ) + ( ( ifirst + 1 ) * strideT2 ) ];

		v1 = ( ( ad11 - ad11l ) * ( ad22 - ad11l ) ) - ( ad12 * ad21 ) + ( ad21 * u12 * ad11l ) + ( ( ad12l - ( ad11l * u12l ) ) * ad21l );
		v2 = ( ( ( ad22l - ad11l ) - ( ad21l * u12l ) - ( ad11 - ad11l ) - ( ad22 - ad11l ) ) + ( ad21 * u12 ) ) * ad21l;
		v3 = ad32l * ad21l;

		istart = ifirst;

		// Apply Householder reflector
		ALPHABUF[ 0 ] = v1;
		WORK[ offsetWork ] = v2;
		WORK[ offsetWork + strideWork ] = v3;
		dlarfg( 3, ALPHABUF, 0, WORK, strideWork, offsetWork, TAUBUF, 0 );
		tau = TAUBUF[ 0 ];
		v1 = ONE;
		v2 = WORK[ offsetWork ];
		v3 = WORK[ offsetWork + strideWork ];

		// DO 290 loop: main implicit double-shift chase
		for ( j = istart; j <= ilast - 2; j++ ) {
			if ( j > istart ) {
				v1 = H[ offsetH + ( j * strideH1 ) + ( ( j - 1 ) * strideH2 ) ];
				v2 = H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( ( j - 1 ) * strideH2 ) ];
				v3 = H[ offsetH + ( ( j + 2 ) * strideH1 ) + ( ( j - 1 ) * strideH2 ) ];

				ALPHABUF[ 0 ] = v1;
				WORK[ offsetWork ] = v2;
				WORK[ offsetWork + strideWork ] = v3;
				dlarfg( 3, ALPHABUF, 0, WORK, strideWork, offsetWork, TAUBUF, 0 );
				tau = TAUBUF[ 0 ];
				v1 = ONE;
				v2 = WORK[ offsetWork ];
				v3 = WORK[ offsetWork + strideWork ];

				H[ offsetH + ( j * strideH1 ) + ( ( j - 1 ) * strideH2 ) ] = ALPHABUF[ 0 ];
				H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( ( j - 1 ) * strideH2 ) ] = ZERO;
				H[ offsetH + ( ( j + 2 ) * strideH1 ) + ( ( j - 1 ) * strideH2 ) ] = ZERO;
			}

			t2 = tau * v2;
			t3 = tau * v3;

			// Apply reflector from the left to H (DO 230)
			for ( jc = j; jc <= ilastm; jc++ ) {
				temp = H[ offsetH + ( j * strideH1 ) + ( jc * strideH2 ) ] + ( v2 * H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( jc * strideH2 ) ] ) + ( v3 * H[ offsetH + ( ( j + 2 ) * strideH1 ) + ( jc * strideH2 ) ] );
				H[ offsetH + ( j * strideH1 ) + ( jc * strideH2 ) ] -= temp * tau;
				H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( jc * strideH2 ) ] -= temp * t2;
				H[ offsetH + ( ( j + 2 ) * strideH1 ) + ( jc * strideH2 ) ] -= temp * t3;
				temp2 = T[ offsetT + ( j * strideT1 ) + ( jc * strideT2 ) ] + ( v2 * T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( jc * strideT2 ) ] ) + ( v3 * T[ offsetT + ( ( j + 2 ) * strideT1 ) + ( jc * strideT2 ) ] );
				T[ offsetT + ( j * strideT1 ) + ( jc * strideT2 ) ] -= temp2 * tau;
				T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( jc * strideT2 ) ] -= temp2 * t2;
				T[ offsetT + ( ( j + 2 ) * strideT1 ) + ( jc * strideT2 ) ] -= temp2 * t3;
			}
			if ( ilq ) {
				// Apply reflector from right to Q (DO 240)
				for ( jr = 0; jr < N; jr++ ) {
					temp = Q[ offsetQ + ( jr * strideQ1 ) + ( j * strideQ2 ) ] + ( v2 * Q[ offsetQ + ( jr * strideQ1 ) + ( ( j + 1 ) * strideQ2 ) ] ) + ( v3 * Q[ offsetQ + ( jr * strideQ1 ) + ( ( j + 2 ) * strideQ2 ) ] );
					Q[ offsetQ + ( jr * strideQ1 ) + ( j * strideQ2 ) ] -= temp * tau;
					Q[ offsetQ + ( jr * strideQ1 ) + ( ( j + 1 ) * strideQ2 ) ] -= temp * t2;
					Q[ offsetQ + ( jr * strideQ1 ) + ( ( j + 2 ) * strideQ2 ) ] -= temp * t3;
				}
			}

			// Zero out T(j+2, j) and T(j+1, j) using Givens rotations
			ilpivt = false;
			temp = maxnum( Math.abs( T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( ( j + 1 ) * strideT2 ) ] ), Math.abs( T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( ( j + 2 ) * strideT2 ) ] ) );
			temp2 = maxnum( Math.abs( T[ offsetT + ( ( j + 2 ) * strideT1 ) + ( ( j + 1 ) * strideT2 ) ] ), Math.abs( T[ offsetT + ( ( j + 2 ) * strideT1 ) + ( ( j + 2 ) * strideT2 ) ] ) );

			if ( maxnum( temp, temp2 ) < SAFMIN ) {
				scale = ZERO;
				u1 = ONE;
				u2 = ZERO;
			} else if ( temp >= temp2 ) {
				w11 = T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( ( j + 1 ) * strideT2 ) ];
				w21 = T[ offsetT + ( ( j + 2 ) * strideT1 ) + ( ( j + 1 ) * strideT2 ) ];
				w12 = T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( ( j + 2 ) * strideT2 ) ];
				w22 = T[ offsetT + ( ( j + 2 ) * strideT1 ) + ( ( j + 2 ) * strideT2 ) ];
				u1 = T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( j * strideT2 ) ];
				u2 = T[ offsetT + ( ( j + 2 ) * strideT1 ) + ( j * strideT2 ) ];
			} else {
				w21 = T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( ( j + 1 ) * strideT2 ) ];
				w11 = T[ offsetT + ( ( j + 2 ) * strideT1 ) + ( ( j + 1 ) * strideT2 ) ];
				w22 = T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( ( j + 2 ) * strideT2 ) ];
				w12 = T[ offsetT + ( ( j + 2 ) * strideT1 ) + ( ( j + 2 ) * strideT2 ) ];
				u2 = T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( j * strideT2 ) ];
				u1 = T[ offsetT + ( ( j + 2 ) * strideT1 ) + ( j * strideT2 ) ];
			}

			// Pivot if needed
			if ( Math.abs( w12 ) > Math.abs( w11 ) ) {
				ilpivt = true;
				temp = w12;
				temp2 = w22;
				w12 = w11;
				w22 = w21;
				w11 = temp;
				w21 = temp2;
			}

			// Gaussian elimination
			temp = w21 / w11;
			u2 -= ( temp * u1 );
			w22 -= ( temp * w12 );
			w21 = ZERO;

			// Compute scale
			scale = ONE;
			if ( Math.abs( w22 ) < SAFMIN ) {
				scale = ZERO;
				u2 = ONE;
				u1 = -w12 / w11;
			} else {
				if ( Math.abs( w22 ) < Math.abs( u2 ) ) {
					scale = Math.abs( w22 / u2 );
				}
				if ( Math.abs( w11 ) < Math.abs( u1 ) ) {
					scale = minnum( scale, Math.abs( w11 / u1 ) );
				}

				// Back-substitution
				u2 = ( scale * u2 ) / w22;
				u1 = ( ( scale * u1 ) - ( w12 * u2 ) ) / w11;
			}

			// Undo pivot
			if ( ilpivt ) {
				temp = u2;
				u2 = u1;
				u1 = temp;
			}

			// Construct Householder reflector
			t1 = Math.sqrt( ( scale * scale ) + ( u1 * u1 ) + ( u2 * u2 ) );
			tau = ONE + ( scale / t1 );
			vs = -ONE / ( scale + t1 );
			v1 = ONE;
			v2 = vs * u1;
			v3 = vs * u2;

			// Apply reflector from the right to H (DO 260)
			t2 = tau * v2;
			t3 = tau * v3;
			for ( jr = ifrstm; jr <= Math.min( j + 3, ilast ); jr++ ) {
				temp = H[ offsetH + ( jr * strideH1 ) + ( j * strideH2 ) ] + ( v2 * H[ offsetH + ( jr * strideH1 ) + ( ( j + 1 ) * strideH2 ) ] ) + ( v3 * H[ offsetH + ( jr * strideH1 ) + ( ( j + 2 ) * strideH2 ) ] );
				H[ offsetH + ( jr * strideH1 ) + ( j * strideH2 ) ] -= temp * tau;
				H[ offsetH + ( jr * strideH1 ) + ( ( j + 1 ) * strideH2 ) ] -= temp * t2;
				H[ offsetH + ( jr * strideH1 ) + ( ( j + 2 ) * strideH2 ) ] -= temp * t3;
			}
			// Apply reflector from the right to T (DO 270)
			for ( jr = ifrstm; jr <= j + 2; jr++ ) {
				temp = T[ offsetT + ( jr * strideT1 ) + ( j * strideT2 ) ] + ( v2 * T[ offsetT + ( jr * strideT1 ) + ( ( j + 1 ) * strideT2 ) ] ) + ( v3 * T[ offsetT + ( jr * strideT1 ) + ( ( j + 2 ) * strideT2 ) ] );
				T[ offsetT + ( jr * strideT1 ) + ( j * strideT2 ) ] -= temp * tau;
				T[ offsetT + ( jr * strideT1 ) + ( ( j + 1 ) * strideT2 ) ] -= temp * t2;
				T[ offsetT + ( jr * strideT1 ) + ( ( j + 2 ) * strideT2 ) ] -= temp * t3;
			}
			if ( ilz ) {
				// Apply reflector from the right to Z (DO 280)
				for ( jr = 0; jr < N; jr++ ) {
					temp = Z[ offsetZ + ( jr * strideZ1 ) + ( j * strideZ2 ) ] + ( v2 * Z[ offsetZ + ( jr * strideZ1 ) + ( ( j + 1 ) * strideZ2 ) ] ) + ( v3 * Z[ offsetZ + ( jr * strideZ1 ) + ( ( j + 2 ) * strideZ2 ) ] );
					Z[ offsetZ + ( jr * strideZ1 ) + ( j * strideZ2 ) ] -= temp * tau;
					Z[ offsetZ + ( jr * strideZ1 ) + ( ( j + 1 ) * strideZ2 ) ] -= temp * t2;
					Z[ offsetZ + ( jr * strideZ1 ) + ( ( j + 2 ) * strideZ2 ) ] -= temp * t3;
				}
			}
			T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( j * strideT2 ) ] = ZERO;
			T[ offsetT + ( ( j + 2 ) * strideT1 ) + ( j * strideT2 ) ] = ZERO;
		}
		// End DO 290

		// Last step: 2x2 rotation to finish the chase (after DO 290)
		j = ilast - 1;
		temp = H[ offsetH + ( j * strideH1 ) + ( ( j - 1 ) * strideH2 ) ];
		dlartg( temp, H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( ( j - 1 ) * strideH2 ) ], cOut, sOut, r );
		c = cOut[ 0 ];
		s = sOut[ 0 ];
		H[ offsetH + ( j * strideH1 ) + ( ( j - 1 ) * strideH2 ) ] = r[ 0 ];
		H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( ( j - 1 ) * strideH2 ) ] = ZERO;

		// Apply from left (DO 300)
		for ( jc = j; jc <= ilastm; jc++ ) {
			temp = ( c * H[ offsetH + ( j * strideH1 ) + ( jc * strideH2 ) ] ) + ( s * H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( jc * strideH2 ) ] );
			H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( jc * strideH2 ) ] = ( -s * H[ offsetH + ( j * strideH1 ) + ( jc * strideH2 ) ] ) + ( c * H[ offsetH + ( ( j + 1 ) * strideH1 ) + ( jc * strideH2 ) ] );
			H[ offsetH + ( j * strideH1 ) + ( jc * strideH2 ) ] = temp;
			temp2 = ( c * T[ offsetT + ( j * strideT1 ) + ( jc * strideT2 ) ] ) + ( s * T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( jc * strideT2 ) ] );
			T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( jc * strideT2 ) ] = ( -s * T[ offsetT + ( j * strideT1 ) + ( jc * strideT2 ) ] ) + ( c * T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( jc * strideT2 ) ] );
			T[ offsetT + ( j * strideT1 ) + ( jc * strideT2 ) ] = temp2;
		}
		if ( ilq ) {
			for ( jr = 0; jr < N; jr++ ) {
				temp = ( c * Q[ offsetQ + ( jr * strideQ1 ) + ( j * strideQ2 ) ] ) + ( s * Q[ offsetQ + ( jr * strideQ1 ) + ( ( j + 1 ) * strideQ2 ) ] );
				Q[ offsetQ + ( jr * strideQ1 ) + ( ( j + 1 ) * strideQ2 ) ] = ( -s * Q[ offsetQ + ( jr * strideQ1 ) + ( j * strideQ2 ) ] ) + ( c * Q[ offsetQ + ( jr * strideQ1 ) + ( ( j + 1 ) * strideQ2 ) ] );
				Q[ offsetQ + ( jr * strideQ1 ) + ( j * strideQ2 ) ] = temp;
			}
		}

		// Compute right Givens to zero T(j+1, j)
		temp = T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( ( j + 1 ) * strideT2 ) ];
		dlartg( temp, T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( j * strideT2 ) ], cOut, sOut, r );
		c = cOut[ 0 ];
		s = sOut[ 0 ];
		T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( ( j + 1 ) * strideT2 ) ] = r[ 0 ];
		T[ offsetT + ( ( j + 1 ) * strideT1 ) + ( j * strideT2 ) ] = ZERO;

		// Apply from right to H (DO 320)
		for ( jr = ifrstm; jr <= ilast; jr++ ) {
			temp = ( c * H[ offsetH + ( jr * strideH1 ) + ( ( j + 1 ) * strideH2 ) ] ) + ( s * H[ offsetH + ( jr * strideH1 ) + ( j * strideH2 ) ] );
			H[ offsetH + ( jr * strideH1 ) + ( j * strideH2 ) ] = ( -s * H[ offsetH + ( jr * strideH1 ) + ( ( j + 1 ) * strideH2 ) ] ) + ( c * H[ offsetH + ( jr * strideH1 ) + ( j * strideH2 ) ] );
			H[ offsetH + ( jr * strideH1 ) + ( ( j + 1 ) * strideH2 ) ] = temp;
		}
		// Apply from right to T (DO 330)
		for ( jr = ifrstm; jr <= ilast - 1; jr++ ) {
			temp = ( c * T[ offsetT + ( jr * strideT1 ) + ( ( j + 1 ) * strideT2 ) ] ) + ( s * T[ offsetT + ( jr * strideT1 ) + ( j * strideT2 ) ] );
			T[ offsetT + ( jr * strideT1 ) + ( j * strideT2 ) ] = ( -s * T[ offsetT + ( jr * strideT1 ) + ( ( j + 1 ) * strideT2 ) ] ) + ( c * T[ offsetT + ( jr * strideT1 ) + ( j * strideT2 ) ] );
			T[ offsetT + ( jr * strideT1 ) + ( ( j + 1 ) * strideT2 ) ] = temp;
		}
		if ( ilz ) {
			for ( jr = 0; jr < N; jr++ ) {
				temp = ( c * Z[ offsetZ + ( jr * strideZ1 ) + ( ( j + 1 ) * strideZ2 ) ] ) + ( s * Z[ offsetZ + ( jr * strideZ1 ) + ( j * strideZ2 ) ] );
				Z[ offsetZ + ( jr * strideZ1 ) + ( j * strideZ2 ) ] = ( -s * Z[ offsetZ + ( jr * strideZ1 ) + ( ( j + 1 ) * strideZ2 ) ] ) + ( c * Z[ offsetZ + ( jr * strideZ1 ) + ( j * strideZ2 ) ] );
				Z[ offsetZ + ( jr * strideZ1 ) + ( ( j + 1 ) * strideZ2 ) ] = temp;
			}
		}
		// Label 350: continue
	}
}

// -----------------------------------------------------------------------
// Label 380: handle eigenvalues below the active block (j=0..ilo-1)
// -----------------------------------------------------------------------
/**
* Stores the eigenvalues for rows below the active block (j < ilo) and handles negative diagonal entries of T.
*
* @private
* @param {number} ilo - start index of balanced submatrix (0-based)
* @param {boolean} ilschr - true if the full Schur form (S, P) is being computed
* @param {boolean} ilz - true if the Schur vectors `Z` are being updated
* @param {number} N - order of the matrices H and T
* @param {Float64Array} H - upper Hessenberg matrix
* @param {number} strideH1 - first dimension stride of H
* @param {number} strideH2 - second dimension stride of H
* @param {number} offsetH - starting index for H
* @param {Float64Array} T - upper triangular matrix
* @param {number} strideT1 - first dimension stride of T
* @param {number} strideT2 - second dimension stride of T
* @param {number} offsetT - starting index for T
* @param {Float64Array} ALPHAR - real parts of generalized eigenvalues
* @param {number} strideALPHAR - stride for ALPHAR
* @param {number} offsetALPHAR - starting index for ALPHAR
* @param {Float64Array} ALPHAI - imaginary parts of generalized eigenvalues
* @param {number} strideALPHAI - stride for ALPHAI
* @param {number} offsetALPHAI - starting index for ALPHAI
* @param {Float64Array} BETA - scaling factors for eigenvalues
* @param {number} strideBETA - stride for BETA
* @param {number} offsetBETA - starting index for BETA
* @param {Float64Array} Z - right Schur vectors
* @param {number} strideZ1 - first dimension stride of Z
* @param {number} strideZ2 - second dimension stride of Z
* @param {number} offsetZ - starting index for Z
*/
function handleLowEigenvalues( ilo, ilschr, ilz, N, H, strideH1, strideH2, offsetH, T, strideT1, strideT2, offsetT, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, Z, strideZ1, strideZ2, offsetZ ) { // eslint-disable-line max-len, max-params
	let jr, j;

	for ( j = 0; j < ilo; j++ ) {
		if ( T[ offsetT + ( j * strideT1 ) + ( j * strideT2 ) ] < ZERO ) {
			if ( ilschr ) {
				for ( jr = 0; jr <= j; jr++ ) {
					H[ offsetH + ( jr * strideH1 ) + ( j * strideH2 ) ] = -H[ offsetH + ( jr * strideH1 ) + ( j * strideH2 ) ];
					T[ offsetT + ( jr * strideT1 ) + ( j * strideT2 ) ] = -T[ offsetT + ( jr * strideT1 ) + ( j * strideT2 ) ];
				}
			} else {
				H[ offsetH + ( j * strideH1 ) + ( j * strideH2 ) ] = -H[ offsetH + ( j * strideH1 ) + ( j * strideH2 ) ];
				T[ offsetT + ( j * strideT1 ) + ( j * strideT2 ) ] = -T[ offsetT + ( j * strideT1 ) + ( j * strideT2 ) ];
			}
			if ( ilz ) {
				for ( jr = 0; jr < N; jr++ ) {
					Z[ offsetZ + ( jr * strideZ1 ) + ( j * strideZ2 ) ] = -Z[ offsetZ + ( jr * strideZ1 ) + ( j * strideZ2 ) ];
				}
			}
		}
		ALPHAR[ offsetALPHAR + ( j * strideALPHAR ) ] = H[ offsetH + ( j * strideH1 ) + ( j * strideH2 ) ];
		ALPHAI[ offsetALPHAI + ( j * strideALPHAI ) ] = ZERO;
		BETA[ offsetBETA + ( j * strideBETA ) ] = T[ offsetT + ( j * strideT1 ) + ( j * strideT2 ) ];
	}
	return 0;
}


// EXPORTS //

export default dhgeqz;

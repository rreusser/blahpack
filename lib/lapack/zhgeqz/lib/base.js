/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, no-var */

// MODULES //

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { hypot, maxnum, reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import zlanhs from '../../zlanhs/lib/base.js';
import zlaset from '../../zlaset/lib/base.js';
import zlartg from '../../zlartg/lib/base.js';
import zladiv from '../../zladiv/lib/base.js';
import zscal from '../../../blas/zscal/lib/base.js';
import zrot from '../../zrot/lib/base.js';
import cmplx from '../../../cmplx.js';
import mixed from '../../../mixed.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const CZERO = new Complex128( 0.0, 0.0 );
const CONE = new Complex128( 1.0, 0.0 );
const SIGNBC = { 're': 0.0, 'im': 0.0 }; // conj( T(j,j) ) / |T(j,j)|, the ZSCAL argument

const ZERO = 0.0;
const ONE = 1.0;
const HALF = 0.5;

// Scratch Complex128Array buffers for zladiv calls:
const ZLADIV_X = new Complex128Array( 1 );
const ZLADIV_Y = new Complex128Array( 1 );
const ZLADIV_OUT = new Complex128Array( 1 );
const ZLADIV_Xv = reinterpret( ZLADIV_X, 0 );
const ZLADIV_Yv = reinterpret( ZLADIV_Y, 0 );
const ZLADIV_OUTv = reinterpret( ZLADIV_OUT, 0 );

const f = new Complex128Array( 1 ); // scratch, zeroed where it was allocated
const g = new Complex128Array( 1 ); // scratch, zeroed where it was allocated
const sArr = new Complex128Array( 1 ); // scratch, zeroed where it was allocated
const rArr = new Complex128Array( 1 ); // scratch, zeroed where it was allocated

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const C_ARR = new Float64Array( 1 );
const S_ZHGEQZ = new Float64Array( 2 );
const CTEMP = new Float64Array( 2 );
const CTEMP2 = new Float64Array( 2 );
const CTEMP3 = new Float64Array( 2 );
const ESHIFT = new Float64Array( 2 );
const SHIFT = new Float64Array( 2 );
const AD11 = new Float64Array( 2 );
const AD12 = new Float64Array( 2 );
const AD21 = new Float64Array( 2 );
const AD22 = new Float64Array( 2 );
const U12 = new Float64Array( 2 );
const ABI22 = new Float64Array( 2 );
const ABI12 = new Float64Array( 2 );
const X_ZHGEQZ = new Float64Array( 2 );
const Y_ZHGEQZ = new Float64Array( 2 );


// MAIN //

/**
* Compute the eigenvalues of a complex matrix pair (H, T), where H is
* upper Hessenberg and T is upper triangular, using the single-shift QZ
* method. Optionally compute the Schur form and/or Schur vectors.
*
* Complex elements are stored as interleaved real/imaginary pairs.
* Element (i, j) has real part at `offset + i*stride1 + j*stride2` and
* imaginary part at `offset + i*stride1 + j*stride2 + 1`.
*
* @private
* @param {('eigenvalues'|'schur')} job - `'eigenvalues'` or `'schur'`
* @param {('none'|'initialize'|'update')} compq - `'none'`, `'initialize'`, or `'update'`
* @param {('none'|'initialize'|'update')} compz - `'none'`, `'initialize'`, or `'update'`
* @param {NonNegativeInteger} N - order of matrices H, T, Q, Z
* @param {integer} ilo - start of active block (0-based)
* @param {integer} ihi - end of active block (0-based)
* @param {Complex128Array} H - upper Hessenberg matrix
* @param {integer} strideH1 - row stride for H (complex elements)
* @param {integer} strideH2 - column stride for H (complex elements)
* @param {NonNegativeInteger} offsetH - starting index for H (complex elements)
* @param {Complex128Array} T - upper triangular matrix
* @param {integer} strideT1 - row stride for T (complex elements)
* @param {integer} strideT2 - column stride for T (complex elements)
* @param {NonNegativeInteger} offsetT - starting index for T (complex elements)
* @param {Complex128Array} ALPHA - output eigenvalue numerators
* @param {integer} strideALPHA - stride for ALPHA (complex elements)
* @param {NonNegativeInteger} offsetALPHA - starting index for ALPHA (complex elements)
* @param {Complex128Array} BETA - output eigenvalue denominators
* @param {integer} strideBETA - stride for BETA (complex elements)
* @param {NonNegativeInteger} offsetBETA - starting index for BETA (complex elements)
* @param {Complex128Array} Q - left Schur vectors
* @param {integer} strideQ1 - row stride for Q (complex elements)
* @param {integer} strideQ2 - column stride for Q (complex elements)
* @param {NonNegativeInteger} offsetQ - starting index for Q (complex elements)
* @param {Complex128Array} Z - right Schur vectors
* @param {integer} strideZ1 - row stride for Z (complex elements)
* @param {integer} strideZ2 - column stride for Z (complex elements)
* @param {NonNegativeInteger} offsetZ - starting index for Z (complex elements)
* @param {Complex128Array} WORK - workspace
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (complex elements)
* @param {Float64Array} RWORK - real workspace (length >= N)
* @param {integer} strideRWork - stride for RWORK
* @param {NonNegativeInteger} offsetRWork - starting index for RWORK
* @returns {integer} INFO: 0=success, 1..N=QZ did not converge, N+1..2N=shift failed
*/
function zhgeqz( job, compq, compz, N, ilo, ihi, H, strideH1, strideH2, offsetH, T, strideT1, strideT2, offsetT, ALPHA, strideALPHA, offsetALPHA, BETA, strideBETA, offsetBETA, Q, strideQ1, strideQ2, offsetQ, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) {
	let ilazro;

	// ilo and ihi are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	ilo += 1;
	ihi += 1;

	/** @type {number} */
	let ifrstm;
	/** @type {number} */
	let ilastm;
	/** @type {number} */
	let istart;
	/** @type {boolean} */
	let ilschr;
	/** @type {boolean} */
	let ilazr2;
	/** @type {number} */
	let ifirst;
	/** @type {Float64Array} */
	let ctemp2;
	/** @type {Float64Array} */
	let ctemp3;
	/** @type {Float64Array} */
	let eshift;
	/** @type {number} */
	let ascale;
	/** @type {number} */
	let bscale;
	/** @type {number} */
	let safmin;
	const ALPHAv = reinterpret( ALPHA, 0 );
	let jiter, tempr, temp2;
	/** @type {Float64Array} */
	let shift;
	/** @type {Float64Array} */
	let abi22;
	/** @type {Float64Array} */
	let abi12;
	/** @type {Float64Array} */
	let ctemp;
	/** @type {number} */
	let iiter;
	/** @type {number} */
	let ilast;
	const BETAv = reinterpret( BETA, 0 );
	let done, absb, info = NaN, temp;
	/** @type {number} */
	let atol;
	/** @type {number} */
	let btol;
	/** @type {Float64Array} */
	let ad11;
	/** @type {Float64Array} */
	let ad12;
	/** @type {Float64Array} */
	let ad21;
	/** @type {Float64Array} */
	let ad22;
	/** @type {Float64Array} */
	let u12;
	/** @type {boolean} */
	let ilq;
	/** @type {boolean} */
	let ilz;
	/** @type {number} */
	let ulp;
	/** @type {number} */
	let sh1;
	/** @type {number} */
	let sh2;
	/** @type {number} */
	let sq1;
	/** @type {number} */
	let sq2;
	/** @type {number} */
	let st1;
	/** @type {number} */
	let st2;
	/** @type {number} */
	let sz1;
	/** @type {number} */
	let sz2;
	/** @type {number} */
	let rq1;
	/** @type {number} */
	let rz1;
	/** @type {Float64Array} */
	let cArr;
	let fv, gv;
	/** @type {Float64Array} */
	let sv;
	/** @type {Float64Array} */
	let rv;
	const oAL = offsetALPHA * 2;
	const oBE = offsetBETA * 2;
	const sAL = strideALPHA * 2;
	const sBE = strideBETA * 2;
	const Hv = reinterpret( H, 0 );
	const Tv = reinterpret( T, 0 );
	const Qv = reinterpret( Q, 0 );
	const Zv = reinterpret( Z, 0 );
	const oH = offsetH * 2;
	const oT = offsetT * 2;
	let j;
	/** @type {number} */
	let c;
	/** @type {Float64Array} */
	let s;
	/** @type {Complex128Array} */
	/** @type {Complex128Array} */
	/** @type {Float64Array} */
	let x;
	/** @type {Float64Array} */
	let y;

	// Float64-based strides for direct Hv/Tv/Qv/Zv indexing
	sh1 = strideH1 * 2;
	sh2 = strideH2 * 2;
	st1 = strideT1 * 2;
	st2 = strideT2 * 2;
	sq1 = strideQ1 * 2;
	sq2 = strideQ2 * 2;
	sz1 = strideZ1 * 2;
	sz2 = strideZ2 * 2;

	// Decode job parameters
	ilschr = ( job === 'schur' );
	ilq = ( compq === 'update' || compq === 'initialize' );
	ilz = ( compz === 'update' || compz === 'initialize' );

	// Quick return: WORK(1) = 1
	if ( N <= 0 ) {
		return optimalWork( WORK, offsetWork, 1, 0 );
	}

	// Zrot strides: in complex elements (same as input strides now)
	rq1 = strideQ1;
	rz1 = strideZ1;

	// Working arrays for zlartg
	fv = reinterpret( f, 0 );
	fv.fill( 0.0 );
	gv = reinterpret( g, 0 );
	gv.fill( 0.0 );
	cArr = C_ARR;
	cArr[ 0 ] = 0.0;
	sv = reinterpret( sArr, 0 );
	sv.fill( 0.0 );
	rv = reinterpret( rArr, 0 );
	rv.fill( 0.0 );
	s = S_ZHGEQZ;
	s.fill( 0.0 );    // complex s for zrot
	ctemp = CTEMP;
	ctemp.fill( 0.0 );
	ctemp2 = CTEMP2;
	ctemp2.fill( 0.0 );
	ctemp3 = CTEMP3;
	ctemp3.fill( 0.0 );
	eshift = ESHIFT;
	eshift.fill( 0.0 ); // (0, 0)
	shift = SHIFT;
	shift.fill( 0.0 );
	ad11 = AD11;
	ad11.fill( 0.0 );
	ad12 = AD12;
	ad12.fill( 0.0 );
	ad21 = AD21;
	ad21.fill( 0.0 );
	ad22 = AD22;
	ad22.fill( 0.0 );
	u12 = U12;
	u12.fill( 0.0 );
	abi22 = ABI22;
	abi22.fill( 0.0 );
	abi12 = ABI12;
	abi12.fill( 0.0 );
	x = X_ZHGEQZ;
	x.fill( 0.0 );
	y = Y_ZHGEQZ;
	y.fill( 0.0 );

	// Initialize Q and Z to identity if requested
	if ( compq === 'initialize' ) {
		zlaset( 'all', N, N,
			CZERO,
			CONE,
			Q, strideQ1, strideQ2, offsetQ
		);
	}
	if ( compz === 'initialize' ) {
		zlaset( 'all', N, N,
			CZERO,
			CONE,
			Z, strideZ1, strideZ2, offsetZ
		);
	}

	// Machine constants
	const in0 = ihi + 1 - ilo;
	safmin = dlamch( 'safe-minimum' );
	ulp = dlamch( 'epsilon' ) * dlamch( 'base' );

	// Compute norms of active submatrix

	// ZLANHS('F', IN, H(ILO,ILO), LDH, RWORK)

	// 0-based: H at (ilo-1, ilo-1)

	// Zlanhs expects strides in complex elements (each = 2 doubles)
	const anorm = zlanhs( 'frobenius', in0, H, strideH1, strideH2, offsetH + (( ilo - 1 ) * strideH1) + (( ilo - 1 ) * strideH2), RWORK, strideRWork, offsetRWork );
	const bnorm = zlanhs( 'frobenius', in0, T, strideT1, strideT2, offsetT + (( ilo - 1 ) * strideT1) + (( ilo - 1 ) * strideT2), RWORK, strideRWork, offsetRWork );
	atol = maxnum( safmin, ulp * anorm );
	btol = maxnum( safmin, ulp * bnorm );
	ascale = ONE / maxnum( safmin, anorm );
	bscale = ONE / maxnum( safmin, bnorm );

	// Set Eigenvalues IHI+1:N (0-based: indices ihi to N-1)
	for ( j = ihi; j < N; j++ ) {
		absb = cabs( Tv, oT + (j * st1) + (j * st2) );
		if ( absb > safmin ) {
			// signbc = conj(T(j,j) / absb)
			SIGNBC.re = mixed.rdivRe( Tv[ oT + (j * st1) + (j * st2) ], Tv[ oT + (j * st1) + (j * st2) + 1 ], absb );
			SIGNBC.im = mixed.rdivIm( Tv[ oT + (j * st1) + (j * st2) ], Tv[ oT + (j * st1) + (j * st2) + 1 ], absb );
			SIGNBC.im = -SIGNBC.im;

			// T(j,j) = absb
			Tv[ oT + (j * st1) + (j * st2) ] = absb;
			Tv[ oT + (j * st1) + (j * st2) + 1 ] = ZERO;
			if ( ilschr ) {
				// ZSCAL(j, signbc, T(1,j), 1) -- j elements (0-based: j elements starting from row 0)
				zscal( j, SIGNBC, T, strideT1, offsetT + (j * strideT2) );

				// ZSCAL(j+1, signbc, H(1,j), 1) -- j+1 elements
				zscal( j + 1, SIGNBC, H, strideH1, offsetH + (j * strideH2) );
			} else {
				// ZSCAL(1, signbc, H(j,j), 1)
				zscal( 1, SIGNBC, H, strideH1, offsetH + (j * strideH1) + (j * strideH2) );
			}
			if ( ilz ) {
				zscal( N, SIGNBC, Z, strideZ1, offsetZ + (j * strideZ2) );
			}
		} else {
			Tv[ oT + (j * st1) + (j * st2) ] = ZERO;
			Tv[ oT + (j * st1) + (j * st2) + 1 ] = ZERO;
		}
		// ALPHA(j) = H(j,j), BETA(j) = T(j,j)
		ALPHAv[ oAL + (j * sAL) ] = Hv[ oH + (j * sh1) + (j * sh2) ];
		ALPHAv[ oAL + (j * sAL) + 1 ] = Hv[ oH + (j * sh1) + (j * sh2) + 1 ];
		BETAv[ oBE + (j * sBE) ] = Tv[ oT + (j * st1) + (j * st2) ];
		BETAv[ oBE + (j * sBE) + 1 ] = Tv[ oT + (j * st1) + (j * st2) + 1 ];
	}

	// If IHI < ILO, skip QZ steps
	if ( ihi < ilo ) {
		return optimalWork( WORK, offsetWork, N, setEigenvaluesBelow() );
	}

	// MAIN QZ ITERATION LOOP
	ilast = ihi - 1; // 0-based (Fortran ILAST=IHI is 1-based)
	if ( ilschr ) {
		ifrstm = 0;     // 0-based (Fortran IFRSTM=1)
		ilastm = N - 1; // 0-based (Fortran ILASTM=N)
	} else {
		ifrstm = ilo - 1; // 0-based
		ilastm = ihi - 1; // 0-based
	}
	iiter = 0;
	eshift[ 0 ] = ZERO;
	eshift[ 1 ] = ZERO;
	const maxit = 30 * ( ihi - ilo + 1 );
	done = false;

	for ( jiter = 1; jiter <= maxit; jiter++ ) {
		// ================================================================
		// Split the matrix if possible.
		// ================================================================
		// Special case: ILAST == ILO-1 (0-based: ilast == ilo-1)
		if ( ilast === ilo - 1 ) {
			// GO TO 60: deflate
			deflateAndExtract();
			if ( done ) {
				return optimalWork( WORK, offsetWork, N, info );
			}
			continue;
		}

		// Check if H(ILAST, ILAST-1) is small
		if ( cabs1At( Hv, oH + (ilast * sh1) + (( ilast - 1 ) * sh2) ) <=
			maxnum( safmin, ulp * ( cabs1At( Hv, oH + (ilast * sh1) + (ilast * sh2) ) +
			cabs1At( Hv, oH + (( ilast - 1 ) * sh1) + (( ilast - 1 ) * sh2) ) ) ) ) {
			Hv[ oH + (ilast * sh1) + (( ilast - 1 ) * sh2) ] = ZERO;
			Hv[ oH + (ilast * sh1) + (( ilast - 1 ) * sh2) + 1 ] = ZERO;
			deflateAndExtract();
			if ( done ) {
				return optimalWork( WORK, offsetWork, N, info );
			}
			continue;
		}

		// Check if T(ILAST, ILAST) is small
		if ( cabs( Tv, oT + (ilast * st1) + (ilast * st2) ) <= btol ) {
			Tv[ oT + (ilast * st1) + (ilast * st2) ] = ZERO;
			Tv[ oT + (ilast * st1) + (ilast * st2) + 1 ] = ZERO;
			handleZeroTdiag();
			if ( done ) {
				return optimalWork( WORK, offsetWork, N, info );
			}
			continue;
		}

		// General case: scan from ILAST-1 down to ILO
		if ( !scanAndProcess() ) {
			// Drop-through is "impossible" - set INFO=2*N+1
			info = (2 * N) + 1;
			return optimalWork( WORK, offsetWork, N, info );
		}
		if ( done ) {
			return optimalWork( WORK, offsetWork, N, info );
		}
	}

	// Non-convergence
	info = ilast + 1; // Convert 0-based to 1-based for INFO
	return optimalWork( WORK, offsetWork, N, info );

	/**
	* Set eigenvalues for indices 0..ilo-2.
	*
	* @private
	* @returns {integer} info value (always 0)
	*/
	function setEigenvaluesBelow() {
		let jj, ab;
		for ( jj = 0; jj < ilo - 1; jj++ ) {
			ab = cabs( Tv, oT + (jj * st1) + (jj * st2) );
			if ( ab > safmin ) {
				SIGNBC.re = mixed.rdivRe( Tv[ oT + (jj * st1) + (jj * st2) ], Tv[ oT + (jj * st1) + (jj * st2) + 1 ], ab );
				SIGNBC.im = mixed.rdivIm( Tv[ oT + (jj * st1) + (jj * st2) ], Tv[ oT + (jj * st1) + (jj * st2) + 1 ], ab );
				SIGNBC.im = -SIGNBC.im;
				Tv[ oT + (jj * st1) + (jj * st2) ] = ab;
				Tv[ oT + (jj * st1) + (jj * st2) + 1 ] = ZERO;
				if ( ilschr ) {
					zscal( jj, SIGNBC, T, strideT1, offsetT + (jj * strideT2) );
					zscal( jj + 1, SIGNBC, H, strideH1, offsetH + (jj * strideH2) );
				} else {
					zscal( 1, SIGNBC, H, strideH1, offsetH + (jj * strideH1) + (jj * strideH2) );
				}
				if ( ilz ) {
					zscal( N, SIGNBC, Z, strideZ1, offsetZ + (jj * strideZ2) );
				}
			} else {
				Tv[ oT + (jj * st1) + (jj * st2) ] = ZERO;
				Tv[ oT + (jj * st1) + (jj * st2) + 1 ] = ZERO;
			}
			ALPHAv[ oAL + (jj * sAL) ] = Hv[ oH + (jj * sh1) + (jj * sh2) ];
			ALPHAv[ oAL + (jj * sAL) + 1 ] = Hv[ oH + (jj * sh1) + (jj * sh2) + 1 ];
			BETAv[ oBE + (jj * sBE) ] = Tv[ oT + (jj * st1) + (jj * st2) ];
			BETAv[ oBE + (jj * sBE) + 1 ] = Tv[ oT + (jj * st1) + (jj * st2) + 1 ];
		}
		return 0;
	}

	/**
	* Handle T(ILAST,ILAST)=0: clear H(ILAST,ILAST-1) then deflate.
	*
	* @private
	* @returns {void}
	*/
	function handleZeroTdiag() {

		// CTEMP = H(ILAST, ILAST)
		const idx1 = oH + (ilast * sh1) + (ilast * sh2);
		fv[ 0 ] = Hv[ idx1 ];
		fv[ 1 ] = Hv[ idx1 + 1 ];

		// G = H(ILAST, ILAST-1)
		const idx2 = oH + (ilast * sh1) + (( ilast - 1 ) * sh2);
		gv[ 0 ] = Hv[ idx2 ];
		gv[ 1 ] = Hv[ idx2 + 1 ];

		zlartg( f, 0, g, 0, cArr, 0, sArr, 0, rArr, 0 );
		c = cArr[ 0 ];
		s[ 0 ] = sv[ 0 ];
		s[ 1 ] = sv[ 1 ];

		// H(ILAST, ILAST) = R
		Hv[ idx1 ] = rv[ 0 ];
		Hv[ idx1 + 1 ] = rv[ 1 ];

		// H(ILAST, ILAST-1) = 0
		Hv[ idx2 ] = ZERO;
		Hv[ idx2 + 1 ] = ZERO;

		// ZROT(ILAST-IFRSTM, H(IFRSTM,ILAST), 1, H(IFRSTM,ILAST-1), 1, C, S)

		// In Fortran: column-wise rotation, iterating over rows from IFRSTM to ILAST-1

		// Count: ILAST - IFRSTM (Fortran 1-based ILAST-IFRSTM)

		// 0-based: ilast - ifrstm
		zrot(
			ilast - ifrstm,
			H, strideH1, offsetH + (ifrstm * strideH1) + (ilast * strideH2),
			H, strideH1, offsetH + (ifrstm * strideH1) + (( ilast - 1 ) * strideH2),
			c, s
		);

		// ZROT(ILAST-IFRSTM, T(IFRSTM,ILAST), 1, T(IFRSTM,ILAST-1), 1, C, S)
		zrot(
			ilast - ifrstm,
			T, strideT1, offsetT + (ifrstm * strideT1) + (ilast * strideT2),
			T, strideT1, offsetT + (ifrstm * strideT1) + (( ilast - 1 ) * strideT2),
			c, s
		);
		if ( ilz ) {
			zrot(
				N,
				Z, rz1, offsetZ + (ilast * strideZ2),
				Z, rz1, offsetZ + (( ilast - 1 ) * strideZ2),
				c, s
			);
		}

		// Fall through to deflate (label 60)
		deflateAndExtract();
	}

	/**
	* Deflate: standardize B diagonal and extract eigenvalue.
	*
	* @private
	* @returns {void}
	*/
	function deflateAndExtract() {
		let idx;
		const ab = cabs( Tv, oT + (ilast * st1) + (ilast * st2) );
		if ( ab > safmin ) {
			SIGNBC.re = mixed.rdivRe( Tv[ oT + (ilast * st1) + (ilast * st2) ], Tv[ oT + (ilast * st1) + (ilast * st2) + 1 ], ab );
			SIGNBC.im = mixed.rdivIm( Tv[ oT + (ilast * st1) + (ilast * st2) ], Tv[ oT + (ilast * st1) + (ilast * st2) + 1 ], ab );
			SIGNBC.im = -SIGNBC.im;
			Tv[ oT + (ilast * st1) + (ilast * st2) ] = ab;
			Tv[ oT + (ilast * st1) + (ilast * st2) + 1 ] = ZERO;
			if ( ilschr ) {
				// ZSCAL(ILAST-IFRSTM, SIGNBC, T(IFRSTM,ILAST), 1)
				zscal( ilast - ifrstm, SIGNBC, T, strideT1, offsetT + (ifrstm * strideT1) + (ilast * strideT2) );

				// ZSCAL(ILAST+1-IFRSTM, SIGNBC, H(IFRSTM,ILAST), 1)
				zscal( ilast + 1 - ifrstm, SIGNBC, H, strideH1, offsetH + (ifrstm * strideH1) + (ilast * strideH2) );
			} else {
				zscal( 1, SIGNBC, H, strideH1, offsetH + (ilast * strideH1) + (ilast * strideH2) );
			}
			if ( ilz ) {
				zscal( N, SIGNBC, Z, strideZ1, offsetZ + (ilast * strideZ2) );
			}
		} else {
			Tv[ oT + (ilast * st1) + (ilast * st2) ] = ZERO;
			Tv[ oT + (ilast * st1) + (ilast * st2) + 1 ] = ZERO;
		}

		// ALPHA(ILAST) = H(ILAST,ILAST), BETA(ILAST) = T(ILAST,ILAST)
		idx = oH + (ilast * sh1) + (ilast * sh2);
		ALPHAv[ oAL + (ilast * sAL) ] = Hv[ idx ];
		ALPHAv[ oAL + (ilast * sAL) + 1 ] = Hv[ idx + 1 ];
		idx = oT + (ilast * st1) + (ilast * st2);
		BETAv[ oBE + (ilast * sBE) ] = Tv[ idx ];
		BETAv[ oBE + (ilast * sBE) + 1 ] = Tv[ idx + 1 ];

		// Next block
		ilast -= 1;
		if ( ilast < ilo - 1 ) {
			// Successful completion: GO TO 190
			info = setEigenvaluesBelow();
			done = true;
			return;
		}

		// Reset counters
		iiter = 0;
		eshift[ 0 ] = ZERO;
		eshift[ 1 ] = ZERO;
		if ( !ilschr ) {
			ilastm = ilast;
			if ( ifrstm > ilast ) {
				ifrstm = ilo - 1; // 0-based
			}
		}
		// GO TO 160 (continue to next iteration of main loop)
	}

	/**
	* Scan from ILAST-1 down to ILO and route to appropriate handler.
	*
	* @private
	* @returns {boolean} true if processing happened, false for drop-through
	*/
	function scanAndProcess() {
		let found, jj;

		// DO 40 J = ILAST-1, ILO, -1 (Fortran 1-based)

		// 0-based: j from ilast-1 down to ilo-1
		found = false;
		for ( jj = ilast - 1; jj >= ilo - 1; jj-- ) {
			// Test 1: H(j, j-1) = 0 or j = ILO (0-based: jj == ilo-1)
			if ( jj === ilo - 1 ) {
				ilazro = true;
			} else if ( cabs1At( Hv, oH + (jj * sh1) + (( jj - 1 ) * sh2) ) <=
					maxnum( safmin, ulp * ( cabs1At( Hv, oH + (jj * sh1) + (jj * sh2) ) +
					cabs1At( Hv, oH + (( jj - 1 ) * sh1) + (( jj - 1 ) * sh2) ) ) ) ) {
				Hv[ oH + (jj * sh1) + (( jj - 1 ) * sh2) ] = ZERO;
				Hv[ oH + (jj * sh1) + (( jj - 1 ) * sh2) + 1 ] = ZERO;
				ilazro = true;
			} else {
				ilazro = false;
			}

			// Test 2: T(j, j) = 0
			if ( cabs( Tv, oT + (jj * st1) + (jj * st2) ) < btol ) {
				Tv[ oT + (jj * st1) + (jj * st2) ] = ZERO;
				Tv[ oT + (jj * st1) + (jj * st2) + 1 ] = ZERO;

				// Test 1a: two consecutive small subdiags
				ilazr2 = false;
				if ( !ilazro ) {
					if ( cabs1At( Hv, oH + (jj * sh1) + (( jj - 1 ) * sh2) ) *
						( ascale * cabs1At( Hv, oH + (( jj + 1 ) * sh1) + (jj * sh2) ) ) <=
						cabs1At( Hv, oH + (jj * sh1) + (jj * sh2) ) * ( ascale * atol ) ) {
						ilazr2 = true;
					}
				}

				if ( ilazro || ilazr2 ) {
					// Both tests pass: split 1x1 block from top (DO 20 loop)
					found = handleBothTestsPass( jj );
					if ( found ) {
						return true;
					}
					// If loop completes without break, go to label 50
					handleZeroTdiag();
					return true;
				}
				// Only test 2 passed: chase zero to T(ILAST,ILAST)
				chaseZeroToBottom( jj );
				handleZeroTdiag();
				return true;
			}
			if ( ilazro ) {
				// Only test 1 passed: ifirst = j, go to QZ step
				ifirst = jj;
				doQZStep();
				return true;
			}
			// Neither test passed, continue scanning
		}
		return false; // drop-through (should be impossible)
	}

	/**
	* Handle case where both tests pass: split 1x1 block.
	*
	* @private
	* @param {integer} jj - 0-based scan index
	* @returns {boolean} true if deflation/QZ entry found, false if loop completed
	*/
	function handleBothTestsPass( jj ) {
		let idx1, idx2, t1r, t1i, kk;
		for ( kk = jj; kk <= ilast - 1; kk++ ) {
			// CTEMP = H(JCH, JCH)
			idx1 = oH + (kk * sh1) + (kk * sh2);
			fv[ 0 ] = Hv[ idx1 ];
			fv[ 1 ] = Hv[ idx1 + 1 ];

			// G = H(JCH+1, JCH)
			idx2 = oH + (( kk + 1 ) * sh1) + (kk * sh2);
			gv[ 0 ] = Hv[ idx2 ];
			gv[ 1 ] = Hv[ idx2 + 1 ];

			zlartg( f, 0, g, 0, cArr, 0, sArr, 0, rArr, 0 );
			c = cArr[ 0 ];
			s[ 0 ] = sv[ 0 ];
			s[ 1 ] = sv[ 1 ];

			// H(JCH, JCH) = R
			Hv[ idx1 ] = rv[ 0 ];
			Hv[ idx1 + 1 ] = rv[ 1 ];

			// H(JCH+1, JCH) = 0
			Hv[ idx2 ] = ZERO;
			Hv[ idx2 + 1 ] = ZERO;

			// ZROT(ILASTM-JCH, H(JCH,JCH+1), LDH, H(JCH+1,JCH+1), LDH, C, S)

			// Row rotation across columns JCH+1..ILASTM

			// Fortran: ILASTM-JCH elements, stride=LDH (column stride)

			// 0-based: ilastm - kk elements
			zrot(
				ilastm - kk,
				H, strideH2, offsetH + (kk * strideH1) + (( kk + 1 ) * strideH2),
				H, strideH2, offsetH + (( kk + 1 ) * strideH1) + (( kk + 1 ) * strideH2),
				c, s
			);

			// Same for T
			zrot(
				ilastm - kk,
				T, strideT2, offsetT + (kk * strideT1) + (( kk + 1 ) * strideT2),
				T, strideT2, offsetT + (( kk + 1 ) * strideT1) + (( kk + 1 ) * strideT2),
				c, s
			);

			// Q rotation with conj(s)
			if ( ilq ) {
				s[ 1 ] = -s[ 1 ]; // conjugate
				zrot(
					N,
					Q, rq1, offsetQ + (kk * strideQ2),
					Q, rq1, offsetQ + (( kk + 1 ) * strideQ2),
					c, s
				);
				s[ 1 ] = -s[ 1 ]; // restore
			}
			// ILAZR2 adjustment
			if ( ilazr2 ) {
				idx1 = oH + (kk * sh1) + (( kk - 1 ) * sh2);
				t1r = Hv[ idx1 ];
				t1i = Hv[ idx1 + 1 ];
				Hv[ idx1 ] = mixed.rmulRe( c, t1r, t1i );
				Hv[ idx1 + 1 ] = mixed.rmulIm( c, t1r, t1i );
			}
			ilazr2 = false;

			// Check convergence
			if ( cabs1At( Tv, oT + (( kk + 1 ) * st1) + (( kk + 1 ) * st2) ) >= btol ) {
				if ( kk + 1 >= ilast ) {
					// GO TO 60
					deflateAndExtract();
					return true;
				}
				ifirst = kk + 1;
				doQZStep();
				return true;
			}
			Tv[ oT + (( kk + 1 ) * st1) + (( kk + 1 ) * st2) ] = ZERO;
			Tv[ oT + (( kk + 1 ) * st1) + (( kk + 1 ) * st2) + 1 ] = ZERO;
		}
		return false; // fall to label 50
	}

	/**
	* Chase the zero in T to T(ILAST,ILAST).
	*
	* @private
	* @param {integer} jj - 0-based starting index
	* @returns {void}
	*/
	function chaseZeroToBottom( jj ) {
		let idx1, idx2, kk;
		for ( kk = jj; kk <= ilast - 1; kk++ ) {
			// CTEMP = T(JCH, JCH+1)
			idx1 = oT + (kk * st1) + (( kk + 1 ) * st2);
			fv[ 0 ] = Tv[ idx1 ];
			fv[ 1 ] = Tv[ idx1 + 1 ];

			// G = T(JCH+1, JCH+1)
			idx2 = oT + (( kk + 1 ) * st1) + (( kk + 1 ) * st2);
			gv[ 0 ] = Tv[ idx2 ];
			gv[ 1 ] = Tv[ idx2 + 1 ];

			zlartg( f, 0, g, 0, cArr, 0, sArr, 0, rArr, 0 );
			c = cArr[ 0 ];
			s[ 0 ] = sv[ 0 ];
			s[ 1 ] = sv[ 1 ];

			// T(JCH, JCH+1) = R
			Tv[ idx1 ] = rv[ 0 ];
			Tv[ idx1 + 1 ] = rv[ 1 ];

			// T(JCH+1, JCH+1) = 0
			Tv[ idx2 ] = ZERO;
			Tv[ idx2 + 1 ] = ZERO;

			// IF(JCH < ILASTM-1) ZROT(ILASTM-JCH-1, T(JCH,JCH+2), LDT, T(JCH+1,JCH+2), LDT, C, S)

			// 0-based: kk < ilastm-1
			if ( kk < ilastm - 1 ) {
				zrot(
					ilastm - kk - 1,
					T, strideT2, offsetT + (kk * strideT1) + (( kk + 2 ) * strideT2),
					T, strideT2, offsetT + (( kk + 1 ) * strideT1) + (( kk + 2 ) * strideT2),
					c, s
				);
			}
			// ZROT(ILASTM-JCH+2, H(JCH,JCH-1), LDH, H(JCH+1,JCH-1), LDH, C, S)
			// Count ILASTM-JCH+2 = ilastm - kk + 2, with ILASTM = ilastm + 1 and JCH = kk + 1
			zrot(
				ilastm - kk + 2,
				H, strideH2, offsetH + (kk * strideH1) + (( kk - 1 ) * strideH2),
				H, strideH2, offsetH + (( kk + 1 ) * strideH1) + (( kk - 1 ) * strideH2),
				c, s
			);

			// Q rotation
			if ( ilq ) {
				s[ 1 ] = -s[ 1 ]; // conjugate
				zrot(
					N,
					Q, rq1, offsetQ + (kk * strideQ2),
					Q, rq1, offsetQ + (( kk + 1 ) * strideQ2),
					c, s
				);
				s[ 1 ] = -s[ 1 ]; // restore
			}

			// Step 2: eliminate H(JCH+1, JCH-1)
			// CTEMP = H(JCH+1, JCH)
			idx1 = oH + (( kk + 1 ) * sh1) + (kk * sh2);
			fv[ 0 ] = Hv[ idx1 ];
			fv[ 1 ] = Hv[ idx1 + 1 ];

			// G = H(JCH+1, JCH-1)
			idx2 = oH + (( kk + 1 ) * sh1) + (( kk - 1 ) * sh2);
			gv[ 0 ] = Hv[ idx2 ];
			gv[ 1 ] = Hv[ idx2 + 1 ];

			zlartg( f, 0, g, 0, cArr, 0, sArr, 0, rArr, 0 );
			c = cArr[ 0 ];
			s[ 0 ] = sv[ 0 ];
			s[ 1 ] = sv[ 1 ];

			// H(JCH+1, JCH) = R
			Hv[ idx1 ] = rv[ 0 ];
			Hv[ idx1 + 1 ] = rv[ 1 ];

			// H(JCH+1, JCH-1) = 0
			Hv[ idx2 ] = ZERO;
			Hv[ idx2 + 1 ] = ZERO;

			// ZROT(JCH+1-IFRSTM, H(IFRSTM,JCH), 1, H(IFRSTM,JCH-1), 1, C, S)

			// Fortran 1-based: JCH+1-IFRSTM elements

			// 0-based: (kk+1) + 1 - (ifrstm+1) = kk + 1 - ifrstm
			zrot(
				kk + 1 - ifrstm,
				H, strideH1, offsetH + (ifrstm * strideH1) + (kk * strideH2),
				H, strideH1, offsetH + (ifrstm * strideH1) + (( kk - 1 ) * strideH2),
				c, s
			);

			// ZROT(JCH-IFRSTM, T(IFRSTM,JCH), 1, T(IFRSTM,JCH-1), 1, C, S)

			// 0-based: kk - ifrstm
			zrot(
				kk - ifrstm,
				T, strideT1, offsetT + (ifrstm * strideT1) + (kk * strideT2),
				T, strideT1, offsetT + (ifrstm * strideT1) + (( kk - 1 ) * strideT2),
				c, s
			);

			// Z rotation
			if ( ilz ) {
				zrot(
					N,
					Z, rz1, offsetZ + (kk * strideZ2),
					Z, rz1, offsetZ + (( kk - 1 ) * strideZ2),
					c, s
				);
			}
		}
	}

	/**
	* Perform a single QZ step.
	*
	* @private
	* @returns {void}
	*/
	function doQZStep() {
		let divi, divr, t1r, t1i, btr, bti, idx, jj;

		iiter += 1;
		if ( !ilschr ) {
			ifrstm = ifirst;
		}

		// Compute shift
		if ( ( iiter % 10 ) === 0 ) {
			// Exceptional shift
			if ( ( iiter % 20 ) === 0 &&
				bscale * cabs1At( Tv, oT + (ilast * st1) + (ilast * st2) ) > safmin ) {
				// eshift += (ascale*H(ilast,ilast)) / (bscale*T(ilast,ilast))
				divr = mixed.rmulRe( bscale, Tv[ oT + (ilast * st1) + (ilast * st2) ], Tv[ oT + (ilast * st1) + (ilast * st2) + 1 ] );
				divi = mixed.rmulIm( bscale, Tv[ oT + (ilast * st1) + (ilast * st2) ], Tv[ oT + (ilast * st1) + (ilast * st2) + 1 ] );
				t1r = mixed.rmulRe( ascale, Hv[ oH + (ilast * sh1) + (ilast * sh2) ], Hv[ oH + (ilast * sh1) + (ilast * sh2) + 1 ] );
				t1i = mixed.rmulIm( ascale, Hv[ oH + (ilast * sh1) + (ilast * sh2) ], Hv[ oH + (ilast * sh1) + (ilast * sh2) + 1 ] );
				cmplx.divTo( ctemp, 0, t1r, t1i, divr, divi );
				eshift[ 0 ] += ctemp[ 0 ];
				eshift[ 1 ] += ctemp[ 1 ];
			} else {
				// eshift += (ascale*H(ilast,ilast-1)) / (bscale*T(ilast-1,ilast-1))
				idx = oT + (( ilast - 1 ) * st1) + (( ilast - 1 ) * st2);
				divr = mixed.rmulRe( bscale, Tv[ idx ], Tv[ idx + 1 ] );
				divi = mixed.rmulIm( bscale, Tv[ idx ], Tv[ idx + 1 ] );
				idx = oH + (ilast * sh1) + (( ilast - 1 ) * sh2);
				t1r = mixed.rmulRe( ascale, Hv[ idx ], Hv[ idx + 1 ] );
				t1i = mixed.rmulIm( ascale, Hv[ idx ], Hv[ idx + 1 ] );
				cmplx.divTo( ctemp, 0, t1r, t1i, divr, divi );
				eshift[ 0 ] += ctemp[ 0 ];
				eshift[ 1 ] += ctemp[ 1 ];
			}
			shift[ 0 ] = eshift[ 0 ];
			shift[ 1 ] = eshift[ 1 ];
		} else {
			// Wilkinson shift
			computeWilkinsonShift();
		}

		// Check for two consecutive small subdiagonals
		istart = ifirst;

		// DO 80 J = ILAST-1, IFIRST+1, -1 (Fortran 1-based)

		// 0-based: jj from ilast-1 down to ifirst+1
		for ( jj = ilast - 1; jj >= ifirst + 1; jj-- ) {
			istart = jj;

			// CTEMP = ASCALE*H(J,J) - SHIFT*(BSCALE*T(J,J))
			idx = oH + (jj * sh1) + (jj * sh2);
			btr = mixed.rmulRe( bscale, Tv[ oT + (jj * st1) + (jj * st2) ], Tv[ oT + (jj * st1) + (jj * st2) + 1 ] );
			bti = mixed.rmulIm( bscale, Tv[ oT + (jj * st1) + (jj * st2) ], Tv[ oT + (jj * st1) + (jj * st2) + 1 ] );
			t1r = mixed.rmulRe( ascale, Hv[ idx ], Hv[ idx + 1 ] ) - ( (shift[ 0 ] * btr) - (shift[ 1 ] * bti) );
			t1i = mixed.rmulIm( ascale, Hv[ idx ], Hv[ idx + 1 ] ) - ( (shift[ 0 ] * bti) + (shift[ 1 ] * btr) );
			temp = Math.abs( t1r ) + Math.abs( t1i );
			temp2 = ascale * cabs1At( Hv, oH + (( jj + 1 ) * sh1) + (jj * sh2) );
			tempr = maxnum( temp, temp2 );
			if ( tempr < ONE && tempr !== ZERO ) {
				temp /= tempr;
				temp2 /= tempr;
			}
			if ( cabs1At( Hv, oH + (jj * sh1) + (( jj - 1 ) * sh2) ) * temp2 <= temp * atol ) {
				// GO TO 90
				break;
			}
		}
		if ( jj < ifirst + 1 ) {
			// Fell through loop: ISTART = IFIRST
			istart = ifirst;
		}

		// Compute CTEMP at ISTART
		idx = oH + (istart * sh1) + (istart * sh2);
		btr = mixed.rmulRe( bscale, Tv[ oT + (istart * st1) + (istart * st2) ], Tv[ oT + (istart * st1) + (istart * st2) + 1 ] );
		bti = mixed.rmulIm( bscale, Tv[ oT + (istart * st1) + (istart * st2) ], Tv[ oT + (istart * st1) + (istart * st2) + 1 ] );
		ctemp[ 0 ] = mixed.rmulRe( ascale, Hv[ idx ], Hv[ idx + 1 ] ) - ( (shift[ 0 ] * btr) - (shift[ 1 ] * bti) );
		ctemp[ 1 ] = mixed.rmulIm( ascale, Hv[ idx ], Hv[ idx + 1 ] ) - ( (shift[ 0 ] * bti) + (shift[ 1 ] * btr) );

		// Initial Q: CTEMP2 = ASCALE * H(ISTART+1, ISTART)
		idx = oH + (( istart + 1 ) * sh1) + (istart * sh2);
		ctemp2[ 0 ] = mixed.rmulRe( ascale, Hv[ idx ], Hv[ idx + 1 ] );
		ctemp2[ 1 ] = mixed.rmulIm( ascale, Hv[ idx ], Hv[ idx + 1 ] );

		// ZLARTG(CTEMP, CTEMP2, C, S, CTEMP3)
		fv[ 0 ] = ctemp[ 0 ];
		fv[ 1 ] = ctemp[ 1 ];
		gv[ 0 ] = ctemp2[ 0 ];
		gv[ 1 ] = ctemp2[ 1 ];
		zlartg( f, 0, g, 0, cArr, 0, sArr, 0, rArr, 0 );
		c = cArr[ 0 ];
		s[ 0 ] = sv[ 0 ];
		s[ 1 ] = sv[ 1 ];

		// QZ sweep: DO 150 J = ISTART, ILAST-1
		doQZSweep();
	}

	/**
	* Compute the Wilkinson shift for QZ iteration.
	*
	* @private
	* @returns {void}
	*/
	function computeWilkinsonShift() {
		let divr, divi, idx, t1r, t1i, t2r, t2i, tr, ti;

		// U12 = (BSCALE*T(ILAST-1,ILAST)) / (BSCALE*T(ILAST,ILAST))
		idx = oT + (( ilast - 1 ) * st1) + (ilast * st2);
		t1r = mixed.rmulRe( bscale, Tv[ idx ], Tv[ idx + 1 ] );
		t1i = mixed.rmulIm( bscale, Tv[ idx ], Tv[ idx + 1 ] );
		idx = oT + (ilast * st1) + (ilast * st2);
		divr = mixed.rmulRe( bscale, Tv[ idx ], Tv[ idx + 1 ] );
		divi = mixed.rmulIm( bscale, Tv[ idx ], Tv[ idx + 1 ] );
		cmplx.divTo( u12, 0, t1r, t1i, divr, divi );

		// AD11 = (ASCALE*H(ILAST-1,ILAST-1)) / (BSCALE*T(ILAST-1,ILAST-1))
		idx = oH + (( ilast - 1 ) * sh1) + (( ilast - 1 ) * sh2);
		t1r = mixed.rmulRe( ascale, Hv[ idx ], Hv[ idx + 1 ] );
		t1i = mixed.rmulIm( ascale, Hv[ idx ], Hv[ idx + 1 ] );
		idx = oT + (( ilast - 1 ) * st1) + (( ilast - 1 ) * st2);
		divr = mixed.rmulRe( bscale, Tv[ idx ], Tv[ idx + 1 ] );
		divi = mixed.rmulIm( bscale, Tv[ idx ], Tv[ idx + 1 ] );
		cmplx.divTo( ad11, 0, t1r, t1i, divr, divi );

		// AD21 = (ASCALE*H(ILAST,ILAST-1)) / (BSCALE*T(ILAST-1,ILAST-1))
		idx = oH + (ilast * sh1) + (( ilast - 1 ) * sh2);
		t1r = mixed.rmulRe( ascale, Hv[ idx ], Hv[ idx + 1 ] );
		t1i = mixed.rmulIm( ascale, Hv[ idx ], Hv[ idx + 1 ] );

		// Denominator same as AD11
		cmplx.divTo( ad21, 0, t1r, t1i, divr, divi );

		// AD12 = (ASCALE*H(ILAST-1,ILAST)) / (BSCALE*T(ILAST,ILAST))
		idx = oH + (( ilast - 1 ) * sh1) + (ilast * sh2);
		t1r = mixed.rmulRe( ascale, Hv[ idx ], Hv[ idx + 1 ] );
		t1i = mixed.rmulIm( ascale, Hv[ idx ], Hv[ idx + 1 ] );
		idx = oT + (ilast * st1) + (ilast * st2);
		divr = mixed.rmulRe( bscale, Tv[ idx ], Tv[ idx + 1 ] );
		divi = mixed.rmulIm( bscale, Tv[ idx ], Tv[ idx + 1 ] );
		cmplx.divTo( ad12, 0, t1r, t1i, divr, divi );

		// AD22 = (ASCALE*H(ILAST,ILAST)) / (BSCALE*T(ILAST,ILAST))
		idx = oH + (ilast * sh1) + (ilast * sh2);
		t1r = mixed.rmulRe( ascale, Hv[ idx ], Hv[ idx + 1 ] );
		t1i = mixed.rmulIm( ascale, Hv[ idx ], Hv[ idx + 1 ] );

		// Same denominator
		cmplx.divTo( ad22, 0, t1r, t1i, divr, divi );

		// ABI22 = AD22 - U12*AD21
		abi22[ 0 ] = ad22[ 0 ] - ( (u12[ 0 ] * ad21[ 0 ]) - (u12[ 1 ] * ad21[ 1 ]) );
		abi22[ 1 ] = ad22[ 1 ] - ( (u12[ 0 ] * ad21[ 1 ]) + (u12[ 1 ] * ad21[ 0 ]) );

		// ABI12 = AD12 - U12*AD11
		abi12[ 0 ] = ad12[ 0 ] - ( (u12[ 0 ] * ad11[ 0 ]) - (u12[ 1 ] * ad11[ 1 ]) );
		abi12[ 1 ] = ad12[ 1 ] - ( (u12[ 0 ] * ad11[ 1 ]) + (u12[ 1 ] * ad11[ 0 ]) );

		// SHIFT = ABI22
		shift[ 0 ] = abi22[ 0 ];
		shift[ 1 ] = abi22[ 1 ];

		// CTEMP = SQRT(ABI12) * SQRT(AD21)

		cmplx.sqrtTo( ctemp, 0, abi12[ 0 ], abi12[ 1 ] );
		cmplx.sqrtTo( ctemp2, 0, ad21[ 0 ], ad21[ 1 ] );

		// ctemp3 = ctemp * ctemp2
		ctemp3[ 0 ] = (ctemp[ 0 ] * ctemp2[ 0 ]) - (ctemp[ 1 ] * ctemp2[ 1 ]);
		ctemp3[ 1 ] = (ctemp[ 0 ] * ctemp2[ 1 ]) + (ctemp[ 1 ] * ctemp2[ 0 ]);
		temp = Math.abs( ctemp3[ 0 ] ) + Math.abs( ctemp3[ 1 ] );

		if ( ctemp3[ 0 ] !== ZERO || ctemp3[ 1 ] !== ZERO ) {
			// X = HALF*(AD11 - SHIFT)
			t1r = ad11[ 0 ] - shift[ 0 ];
			t1i = ad11[ 1 ] - shift[ 1 ];
			x[ 0 ] = mixed.rmulRe( HALF, t1r, t1i );
			x[ 1 ] = mixed.rmulIm( HALF, t1r, t1i );
			temp2 = Math.abs( x[ 0 ] ) + Math.abs( x[ 1 ] );
			temp = maxnum( temp, temp2 );

			// Y = TEMP * SQRT((X/TEMP)**2 + (CTEMP3/TEMP)**2)

			// Complex: (X/TEMP)**2
			t1r = mixed.rdivRe( x[ 0 ], x[ 1 ], temp );
			t1i = mixed.rdivIm( x[ 0 ], x[ 1 ], temp );

			// t1^2
			tr = (t1r * t1r) - (t1i * t1i);
			ti = (t1r * t1i) + (t1i * t1r);

			// (CTEMP3/TEMP)**2
			t2r = mixed.rdivRe( ctemp3[ 0 ], ctemp3[ 1 ], temp );
			t2i = mixed.rdivIm( ctemp3[ 0 ], ctemp3[ 1 ], temp );
			divr = (t2r * t2r) - (t2i * t2i);
			divi = (t2r * t2i) + (t2i * t2r);

			// Sum
			tr += divr;
			ti += divi;

			// Sqrt of sum
			cmplx.sqrtTo( y, 0, tr, ti );

			// Y = TEMP * Y
			t1r = y[ 0 ];
			t1i = y[ 1 ];
			y[ 0 ] = mixed.rmulRe( temp, t1r, t1i );
			y[ 1 ] = mixed.rmulIm( temp, t1r, t1i );

			if ( temp2 > ZERO ) {
				// IF(DBLE(X/TEMP2)*DBLE(Y) + DIMAG(X/TEMP2)*DIMAG(Y) < 0) Y = -Y
				t1r = mixed.rdivRe( x[ 0 ], x[ 1 ], temp2 );
				t1i = mixed.rdivIm( x[ 0 ], x[ 1 ], temp2 );
				if ( (t1r * y[ 0 ]) + (t1i * y[ 1 ]) < ZERO ) {
					y[ 0 ] = -y[ 0 ];
					y[ 1 ] = -y[ 1 ];
				}
			}
			// SHIFT = SHIFT - CTEMP3*ZLADIV(CTEMP3, X+Y)
			// Numerator = ctemp3, denominator = x+y
			t1r = x[ 0 ] + y[ 0 ];
			t1i = x[ 1 ] + y[ 1 ];
			ZLADIV_Xv[ 0 ] = ctemp3[ 0 ];
			ZLADIV_Xv[ 1 ] = ctemp3[ 1 ];
			ZLADIV_Yv[ 0 ] = t1r;
			ZLADIV_Yv[ 1 ] = t1i;
			zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );

			// shift -= ctemp3 * ZLADIV_OUT
			shift[ 0 ] -= ( (ctemp3[ 0 ] * ZLADIV_OUTv[ 0 ]) - (ctemp3[ 1 ] * ZLADIV_OUTv[ 1 ]) );
			shift[ 1 ] -= ( (ctemp3[ 0 ] * ZLADIV_OUTv[ 1 ]) + (ctemp3[ 1 ] * ZLADIV_OUTv[ 0 ]) );
		}
	}

	/**
	* Perform a QZ sweep from ISTART to ILAST-1.
	*
	* @private
	* @returns {void}
	*/
	function doQZSweep() {
		let idx1, idx2, sr, si, p1, p2, p3, p4, jj, kk, mn;

		for ( jj = istart; jj <= ilast - 1; jj++ ) {
			if ( jj > istart ) {
				// CTEMP = H(J, J-1)
				idx1 = oH + (jj * sh1) + (( jj - 1 ) * sh2);
				fv[ 0 ] = Hv[ idx1 ];
				fv[ 1 ] = Hv[ idx1 + 1 ];

				// G = H(J+1, J-1)
				idx2 = oH + (( jj + 1 ) * sh1) + (( jj - 1 ) * sh2);
				gv[ 0 ] = Hv[ idx2 ];
				gv[ 1 ] = Hv[ idx2 + 1 ];

				zlartg( f, 0, g, 0, cArr, 0, sArr, 0, rArr, 0 );
				c = cArr[ 0 ];
				s[ 0 ] = sv[ 0 ];
				s[ 1 ] = sv[ 1 ];

				// H(J, J-1) = R
				Hv[ idx1 ] = rv[ 0 ];
				Hv[ idx1 + 1 ] = rv[ 1 ];

				// H(J+1, J-1) = 0
				Hv[ idx2 ] = ZERO;
				Hv[ idx2 + 1 ] = ZERO;
			}

			// Apply rotation from left to H and T (columns jj..ilastm)
			// new_row_jj = c * row_jj + s * row_{jj+1}
			// new_row_{jj+1} = -conj(s) * row_jj + c * row_{jj+1}
			sr = s[ 0 ];
			si = s[ 1 ];
			p1 = oH + (jj * sh1) + (jj * sh2);
			p2 = p1 + sh1;
			p3 = oT + (jj * st1) + (jj * st2);
			p4 = p3 + st1;
			for ( kk = jj; kk <= ilastm; kk++ ) {
				rotPair( Hv, p1, p2, c, sr, si, sr, -si );

				rotPair( Tv, p3, p4, c, sr, si, sr, -si );

				p1 += sh2;
				p2 += sh2;
				p3 += st2;
				p4 += st2;
			}

			// Q rotation: apply conj(s) from right to columns jj, jj+1
			// new_col_jj = c * col_jj + conj(s) * col_{jj+1}
			// new_col_{jj+1} = -s * col_jj + c * col_{jj+1}
			if ( ilq ) {
				p1 = (offsetQ * 2) + (jj * sq2);
				p2 = p1 + sq2;
				for ( kk = 0; kk < N; kk++ ) {
					rotPair( Qv, p1, p2, c, sr, -si, sr, si );
					p1 += sq1;
					p2 += sq1;
				}
			}

			// Step 2: eliminate T(J+1, J) with rotation from right
			// CTEMP = T(J+1, J+1)
			idx1 = oT + (( jj + 1 ) * st1) + (( jj + 1 ) * st2);
			fv[ 0 ] = Tv[ idx1 ];
			fv[ 1 ] = Tv[ idx1 + 1 ];

			// G = T(J+1, J)
			idx2 = oT + (( jj + 1 ) * st1) + (jj * st2);
			gv[ 0 ] = Tv[ idx2 ];
			gv[ 1 ] = Tv[ idx2 + 1 ];

			zlartg( f, 0, g, 0, cArr, 0, sArr, 0, rArr, 0 );
			c = cArr[ 0 ];
			s[ 0 ] = sv[ 0 ];
			s[ 1 ] = sv[ 1 ];

			// T(J+1, J+1) = R
			Tv[ idx1 ] = rv[ 0 ];
			Tv[ idx1 + 1 ] = rv[ 1 ];

			// T(J+1, J) = 0
			Tv[ idx2 ] = ZERO;
			Tv[ idx2 + 1 ] = ZERO;

			// Apply rotation from right to H (rows ifrstm..min(jj+2, ilast))

			// new_col_{jj+1} = c * col_{jj+1} + s * col_jj

			// new_col_jj = -conj(s) * col_{jj+1} + c * col_jj
			mn = Math.min( jj + 2, ilast );
			sr = s[ 0 ];
			si = s[ 1 ];
			p1 = oH + (ifrstm * sh1) + (( jj + 1 ) * sh2);
			p2 = p1 - sh2;
			for ( kk = ifrstm; kk <= mn; kk++ ) {
				rotPair( Hv, p1, p2, c, sr, si, sr, -si );
				p1 += sh1;
				p2 += sh1;
			}

			// Apply rotation from right to T (rows ifrstm..jj)
			p1 = oT + (ifrstm * st1) + (( jj + 1 ) * st2);
			p2 = p1 - st2;
			for ( kk = ifrstm; kk <= jj; kk++ ) {
				rotPair( Tv, p1, p2, c, sr, si, sr, -si );
				p1 += st1;
				p2 += st1;
			}

			// Z rotation: apply s from right to columns jj+1, jj
			if ( ilz ) {
				p1 = (offsetZ * 2) + (( jj + 1 ) * sz2);
				p2 = p1 - sz2;
				for ( kk = 0; kk < N; kk++ ) {
					rotPair( Zv, p1, p2, c, sr, si, sr, -si );
					p1 += sz1;
					p2 += sz1;
				}
			}
		}
		// Label 160: continue to next iteration
	}
}

// ================================================================
// Utility functions
// ================================================================

/**
* Sets `WORK[offsetWork]` to the optimal workspace size, as the reference does on every exit after its argument checks, and returns `info`.
*
* @private
* @param {Complex128Array} WORK - workspace
* @param {NonNegativeInteger} offsetWork - starting index for WORK (complex elements)
* @param {NonNegativeInteger} size - optimal workspace size
* @param {integer} info - status code
* @returns {integer} `info`
*/
function optimalWork( WORK, offsetWork, size, info ) {
	const wv = reinterpret( WORK, 0 );
	wv[ 2 * offsetWork ] = size;
	wv[ ( 2 * offsetWork ) + 1 ] = 0.0;
	return info;
}

/**
* Applies a plane rotation to the complex pair `( v1, v2 )` at `p1` and `p2` as the reference writes it inline: `v1 = C*v1 + A*v2` and `v2 = -B*v1 + C*v2`, with the real `C` times a complex through lib/mixed.js, and `-B*v1` as Fortran parses it, `-( B*v1 )`.
*
* @private
* @param {Float64Array} v - interleaved complex data
* @param {NonNegativeInteger} p1 - Float64 index of `v1`
* @param {NonNegativeInteger} p2 - Float64 index of `v2`
* @param {number} c - real rotation coefficient
* @param {number} ar - real part of `A`
* @param {number} ai - imaginary part of `A`
* @param {number} br - real part of `B`
* @param {number} bi - imaginary part of `B`
*/
function rotPair( v, p1, p2, c, ar, ai, br, bi ) {
	const v1r = v[ p1 ];
	const v1i = v[ p1 + 1 ];
	const v2r = v[ p2 ];
	const v2i = v[ p2 + 1 ];
	v[ p1 ] = mixed.rmulRe( c, v1r, v1i ) + ( ( ar * v2r ) - ( ai * v2i ) );
	v[ p1 + 1 ] = mixed.rmulIm( c, v1r, v1i ) + ( ( ar * v2i ) + ( ai * v2r ) );
	v[ p2 ] = -( ( br * v1r ) - ( bi * v1i ) ) + mixed.rmulRe( c, v2r, v2i );
	v[ p2 + 1 ] = -( ( br * v1i ) + ( bi * v1r ) ) + mixed.rmulIm( c, v2r, v2i );
}

/**
* Compute |Re(z)| + |Im(z)| at a given offset into an array.
*
* @private
* @param {Float64Array} arr - input array
* @param {integer} idx - index into the array
* @returns {number} sum of absolute values of real and imaginary parts
*/
function cabs1At( arr, idx ) {
	return Math.abs( arr[ idx ] ) + Math.abs( arr[ idx + 1 ] );
}

/**
* Compute |z| = sqrt(re^2 + im^2) at a given offset into an array.
*
* @private
* @param {Float64Array} arr - input array
* @param {integer} idx - index into the array
* @returns {number} absolute value of the complex number
*/
function cabs( arr, idx ) {
	const re = arr[ idx ];
	const im = arr[ idx + 1 ];
	return hypot( re, im );
}


// EXPORTS //

export default zhgeqz;

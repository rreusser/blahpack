/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, max-lines-per-function, max-lines, no-mixed-operators */

// MODULES //

import { maxnum } from '../../../util.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import drot from '../../../blas/drot/lib/strided.js';
import dlamch from '../../dlamch/lib/base.js';
import dlamrg from '../../dlamrg/lib/base.js';
import dlapy2 from '../../dlapy2/lib/base.js';


// VARIABLES //

const EPS = dlamch( 'epsilon' );


// MAIN //

/**
* Merges the two sets of singular values together into a single sorted set. Then it tries to deflate the size of the problem.
*
* ## Notes
*
* -   There are two ways in which deflation can occur: when two or more singular values are close together or if there is a tiny entry in the Z vector.
* -   For each such occurrence the order of the related secular equation problem is reduced by one.
* -   Called from dlasd6.
* -   The index arrays (IDX, IDXP, IDXQ, PERM, GIVCOL) hold 0-based positions (CONVENTIONS S12); the reference's are 1-based.
*
* @private
* @param {integer} icompq - specifies whether singular vectors are to be computed (0: singular values only, 1: compact form)
* @param {integer} nl - row dimension of the upper block (nl >= 1)
* @param {integer} nr - row dimension of the lower block (nr >= 1)
* @param {integer} sqre - 0: lower block is square; 1: lower block is rectangular
* @param {Int32Array} k - output (length-1 array): contains the dimension of the non-deflated matrix, this is the order of the related secular equation
* @param {Float64Array} d - singular values array of dimension N = nl + nr + 1
* @param {integer} strideD - stride for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} z - updating row vector of dimension M = N + sqre
* @param {integer} strideZ - stride for `z`
* @param {NonNegativeInteger} offsetZ - starting index for `z`
* @param {Float64Array} ZW - workspace for z (dimension M)
* @param {integer} strideZW - stride for `ZW`
* @param {NonNegativeInteger} offsetZW - starting index for `ZW`
* @param {Float64Array} VF - first components of right singular vectors (dimension M)
* @param {integer} strideVF - stride for `VF`
* @param {NonNegativeInteger} offsetVF - starting index for `VF`
* @param {Float64Array} VFW - workspace for VF (dimension M)
* @param {integer} strideVFW - stride for `VFW`
* @param {NonNegativeInteger} offsetVFW - starting index for `VFW`
* @param {Float64Array} VL - last components of right singular vectors (dimension M)
* @param {integer} strideVL - stride for `VL`
* @param {NonNegativeInteger} offsetVL - starting index for `VL`
* @param {Float64Array} VLW - workspace for VL (dimension M)
* @param {integer} strideVLW - stride for `VLW`
* @param {NonNegativeInteger} offsetVLW - starting index for `VLW`
* @param {number} alpha - diagonal element associated with the added row
* @param {number} beta - off-diagonal element associated with the added row
* @param {Float64Array} DSIGMA - output array for singular values in secular equation (dimension N)
* @param {integer} strideDSIGMA - stride for `DSIGMA`
* @param {NonNegativeInteger} offsetDSIGMA - starting index for `DSIGMA`
* @param {Int32Array} IDX - output: in entries 1 to N-1, the 0-based permutation (from `dlamrg`) that sorts entries 1 to N-1 of `DSIGMA`, counted from entry 1, so `IDX[i]` names entry `IDX[i] + 1` (the reference's is 1-based); entry 0 is not referenced
* @param {integer} strideIDX - stride for `IDX`
* @param {NonNegativeInteger} offsetIDX - starting index for `IDX`
* @param {Int32Array} IDXP - output: 0-based permutation placing the deflated values of `d` at the end, in entries 1 to N-1 (the reference's is 1-based); entry 0 is not referenced
* @param {integer} strideIDXP - stride for `IDXP`
* @param {NonNegativeInteger} offsetIDXP - starting index for `IDXP`
* @param {Int32Array} IDXQ - input/output: 0-based permutation sorting each sub-problem (the reference's is 1-based): entries 0 to NL-1 sort the upper block and entries NL+1 to N-1 the lower one, each counting from 0 within its block; overwritten
* @param {integer} strideIDXQ - stride for `IDXQ`
* @param {NonNegativeInteger} offsetIDXQ - starting index for `IDXQ`
* @param {Int32Array} PERM - output: 0-based permutation applied to each singular block, in entries 1 to N-1 (the reference's is 1-based); entry 0 and the whole array when `icompq = 0` are not referenced
* @param {integer} stridePERM - stride for `PERM`
* @param {NonNegativeInteger} offsetPERM - starting index for `PERM`
* @param {Int32Array} givptr - output (length-1 array): the number of Givens rotations which took place in this subproblem
* @param {Int32Array} GIVCOL - output: the 0-based pair of columns of each Givens rotation, one row per rotation (`givptr` rows; the reference's are 1-based); not referenced if `icompq = 0`
* @param {integer} strideGIVCOL1 - first dimension stride for `GIVCOL`
* @param {integer} strideGIVCOL2 - second dimension stride for `GIVCOL`
* @param {NonNegativeInteger} offsetGIVCOL - starting index for `GIVCOL`
* @param {Float64Array} GIVNUM - C and S values for Givens rotations (dimension (LDGNUM, 2), not referenced if icompq=0)
* @param {integer} strideGIVNUM1 - first dimension stride for `GIVNUM`
* @param {integer} strideGIVNUM2 - second dimension stride for `GIVNUM`
* @param {NonNegativeInteger} offsetGIVNUM - starting index for `GIVNUM`
* @param {Float64Array} c - output (length-1 array): c contains garbage if SQRE =0 and the C-value of a Givens rotation related to the right null space if SQRE = 1
* @param {Float64Array} s - output (length-1 array): s contains garbage if SQRE =0 and the S-value of a Givens rotation related to the right null space if SQRE = 1
* @returns {integer} status code (0 = success)
*/
function dlasd7( icompq, nl, nr, sqre, k, d, strideD, offsetD, z, strideZ, offsetZ, ZW, strideZW, offsetZW, VF, strideVF, offsetVF, VFW, strideVFW, offsetVFW, VL, strideVL, offsetVL, VLW, strideVLW, offsetVLW, alpha, beta, DSIGMA, strideDSIGMA, offsetDSIGMA, IDX, strideIDX, offsetIDX, IDXP, strideIDXP, offsetIDXP, IDXQ, strideIDXQ, offsetIDXQ, PERM, stridePERM, offsetPERM, givptr, GIVCOL, strideGIVCOL1, strideGIVCOL2, offsetGIVCOL, GIVNUM, strideGIVNUM1, strideGIVNUM2, offsetGIVNUM, c, s ) {
	let givptrLocal, jprev, idxjp, idxj, idxi, tau, tol, K2, jp, K, cLocal, i, j, sLocal;

	const N = nl + nr + 1;
	const M = N + sqre;

	// Parameter validation...
	if ( icompq < 0 || icompq > 1 ) {
		k[ 0 ] = 0;
		givptr[ 0 ] = 0;
		c[ 0 ] = 0.0;
		s[ 0 ] = 0.0;
		return -1;
	}
	if ( nl < 1 ) {
		k[ 0 ] = 0;
		givptr[ 0 ] = 0;
		c[ 0 ] = 0.0;
		s[ 0 ] = 0.0;
		return -2;
	}
	if ( nr < 1 ) {
		k[ 0 ] = 0;
		givptr[ 0 ] = 0;
		c[ 0 ] = 0.0;
		s[ 0 ] = 0.0;
		return -3;
	}
	if ( sqre < 0 || sqre > 1 ) {
		k[ 0 ] = 0;
		givptr[ 0 ] = 0;
		c[ 0 ] = 0.0;
		s[ 0 ] = 0.0;
		return -4;
	}

	// Loop counters and positions are 1-based internally (Fortran convention); array access: arr[ offset + (I-1)*stride ] for 1-based index I.
	// The index arrays IDX, IDXP, IDXQ, PERM and GIVCOL hold 0-based values (CONVENTIONS S12): converted at each read (+1) and write (-1).

	const nlp1 = nl + 1;
	const nlp2 = nl + 2;

	givptrLocal = 0;
	cLocal = 0.0;
	sLocal = 0.0;

	// Generate the first part of the vector Z and move the singular

	// Values in the first part of D one position backward.
	const z1 = alpha * VL[ offsetVL + ( nlp1 - 1 ) * strideVL ];
	VL[ offsetVL + ( nlp1 - 1 ) * strideVL ] = 0.0;
	tau = VF[ offsetVF + ( nlp1 - 1 ) * strideVF ];

	for ( i = nl; i >= 1; i -= 1 ) {
		z[ offsetZ + i * strideZ ] = alpha * VL[ offsetVL + ( i - 1 ) * strideVL ];
		VL[ offsetVL + ( i - 1 ) * strideVL ] = 0.0;
		VF[ offsetVF + i * strideVF ] = VF[ offsetVF + ( i - 1 ) * strideVF ];
		d[ offsetD + i * strideD ] = d[ offsetD + ( i - 1 ) * strideD ];
		IDXQ[ offsetIDXQ + i * strideIDXQ ] = IDXQ[ offsetIDXQ + ( i - 1 ) * strideIDXQ ] + 1;
	}
	VF[ offsetVF ] = tau;

	// Generate the second part of the vector Z.
	for ( i = nlp2; i <= M; i += 1 ) {
		z[ offsetZ + ( i - 1 ) * strideZ ] = beta * VF[ offsetVF + ( i - 1 ) * strideVF ];
		VF[ offsetVF + ( i - 1 ) * strideVF ] = 0.0;
	}

	// Sort the singular values into increasing order.
	for ( i = nlp2; i <= N; i += 1 ) {
		IDXQ[ offsetIDXQ + ( i - 1 ) * strideIDXQ ] += nlp1;
	}

	// DSIGMA, ZW, VFW, VLW are used as storage space.
	for ( i = 2; i <= N; i += 1 ) {
		DSIGMA[ offsetDSIGMA + ( i - 1 ) * strideDSIGMA ] = d[ offsetD + IDXQ[ offsetIDXQ + ( i - 1 ) * strideIDXQ ] * strideD ];
		ZW[ offsetZW + ( i - 1 ) * strideZW ] = z[ offsetZ + IDXQ[ offsetIDXQ + ( i - 1 ) * strideIDXQ ] * strideZ ];
		VFW[ offsetVFW + ( i - 1 ) * strideVFW ] = VF[ offsetVF + IDXQ[ offsetIDXQ + ( i - 1 ) * strideIDXQ ] * strideVF ];
		VLW[ offsetVLW + ( i - 1 ) * strideVLW ] = VL[ offsetVL + IDXQ[ offsetIDXQ + ( i - 1 ) * strideIDXQ ] * strideVL ];
	}

	// Call dlamrg to merge the two sorted sublists.
	// Dlamrg outputs 0-based indices into DSIGMA(2:N), so IDX(I) of the reference is IDX[ I-1 ] + 1.
	dlamrg( nl, nr, DSIGMA, strideDSIGMA, offsetDSIGMA + strideDSIGMA, 1, 1, IDX, strideIDX, offsetIDX + strideIDX );

	// Permute into sorted order.
	for ( i = 2; i <= N; i += 1 ) {
		idxi = IDX[ offsetIDX + ( i - 1 ) * strideIDX ] + 2; // 1 + IDX(I) in Fortran, 1-based
		d[ offsetD + ( i - 1 ) * strideD ] = DSIGMA[ offsetDSIGMA + ( idxi - 1 ) * strideDSIGMA ];
		z[ offsetZ + ( i - 1 ) * strideZ ] = ZW[ offsetZW + ( idxi - 1 ) * strideZW ];
		VF[ offsetVF + ( i - 1 ) * strideVF ] = VFW[ offsetVFW + ( idxi - 1 ) * strideVFW ];
		VL[ offsetVL + ( i - 1 ) * strideVL ] = VLW[ offsetVLW + ( idxi - 1 ) * strideVLW ];
	}

	// Calculate the allowable deflation tolerance.
	tol = maxnum( Math.abs( alpha ), Math.abs( beta ) );
	tol = 8.0 * 8.0 * EPS * maxnum( Math.abs( d[ offsetD + ( N - 1 ) * strideD ] ), tol );

	// Deflation logic. There are 2 kinds:

	// 1) A value in the z-vector is small -> permute to end

	// 2) Two singular values are close -> Givens rotation to zero one z entry

	K = 1;
	K2 = N + 1;

	// First loop: scan from position 2 to N looking for the first non-deflatable entry
	jprev = 0;
	for ( j = 2; j <= N; j += 1 ) {
		if ( Math.abs( z[ offsetZ + ( j - 1 ) * strideZ ] ) <= tol ) {
			// Deflate due to small z component
			K2 -= 1;
			IDXP[ offsetIDXP + ( K2 - 1 ) * strideIDXP ] = j - 1;
			if ( j === N ) {
				// All remaining entries deflated, skip to final section
				jprev = -1; // signal: go directly to label 100
				break;
			}
		} else {
			jprev = j;
			break;
		}
	}

	// Main deflation loop (label 80 in Fortran)
	if ( jprev > 0 ) {
		j = jprev;
		while ( true ) {
			j += 1;
			if ( j > N ) {
				break;
			}
			if ( Math.abs( z[ offsetZ + ( j - 1 ) * strideZ ] ) <= tol ) {
				// Deflate due to small z component
				K2 -= 1;
				IDXP[ offsetIDXP + ( K2 - 1 ) * strideIDXP ] = j - 1;
			} else if ( Math.abs( d[ offsetD + ( j - 1 ) * strideD ] - d[ offsetD + ( jprev - 1 ) * strideD ] ) <= tol ) {
				// Deflation is possible
				sLocal = z[ offsetZ + ( jprev - 1 ) * strideZ ];
				cLocal = z[ offsetZ + ( j - 1 ) * strideZ ];

				// Find sqrt(a**2+b**2) without overflow or destructive underflow
				tau = dlapy2( cLocal, sLocal );
				z[ offsetZ + ( j - 1 ) * strideZ ] = tau;
				z[ offsetZ + ( jprev - 1 ) * strideZ ] = 0.0;
				cLocal /= tau;
				sLocal = -sLocal / tau;

				// Record the appropriate Givens rotation
				if ( icompq === 1 ) {
					givptrLocal += 1;
					idxjp = IDXQ[ offsetIDXQ + ( ( IDX[ offsetIDX + ( jprev - 1 ) * strideIDX ] + 1 ) * strideIDXQ ) ] + 1; // IDXQ( IDX(JPREV)+1 ) in Fortran, as the reference's 1-based column
					idxj = IDXQ[ offsetIDXQ + ( ( IDX[ offsetIDX + ( j - 1 ) * strideIDX ] + 1 ) * strideIDXQ ) ] + 1; // IDXQ( IDX(J)+1 ) in Fortran, as the reference's 1-based column
					if ( idxjp <= nlp1 ) {
						idxjp -= 1;
					}
					if ( idxj <= nlp1 ) {
						idxj -= 1;
					}
					GIVCOL[ offsetGIVCOL + ( givptrLocal - 1 ) * strideGIVCOL1 + strideGIVCOL2 ] = idxjp - 1; // GIVCOL(GIVPTR, 2), 0-based
					GIVCOL[ offsetGIVCOL + ( givptrLocal - 1 ) * strideGIVCOL1 ] = idxj - 1; // GIVCOL(GIVPTR, 1), 0-based
					GIVNUM[ offsetGIVNUM + ( givptrLocal - 1 ) * strideGIVNUM1 + strideGIVNUM2 ] = cLocal; // GIVNUM(GIVPTR, 2)
					GIVNUM[ offsetGIVNUM + ( givptrLocal - 1 ) * strideGIVNUM1 ] = sLocal; // GIVNUM(GIVPTR, 1)
				}

				drot( 1, VF, strideVF, offsetVF + ( jprev - 1 ) * strideVF, VF, strideVF, offsetVF + ( j - 1 ) * strideVF, cLocal, sLocal );
				drot( 1, VL, strideVL, offsetVL + ( jprev - 1 ) * strideVL, VL, strideVL, offsetVL + ( j - 1 ) * strideVL, cLocal, sLocal );

				K2 -= 1;
				IDXP[ offsetIDXP + ( K2 - 1 ) * strideIDXP ] = jprev - 1;
				jprev = j;
			} else {
				K += 1;
				ZW[ offsetZW + ( K - 1 ) * strideZW ] = z[ offsetZ + ( jprev - 1 ) * strideZ ];
				DSIGMA[ offsetDSIGMA + ( K - 1 ) * strideDSIGMA ] = d[ offsetD + ( jprev - 1 ) * strideD ];
				IDXP[ offsetIDXP + ( K - 1 ) * strideIDXP ] = jprev - 1;
				jprev = j;
			}
		}

		// Record the last singular value (label 90)
		K += 1;
		ZW[ offsetZW + ( K - 1 ) * strideZW ] = z[ offsetZ + ( jprev - 1 ) * strideZ ];
		DSIGMA[ offsetDSIGMA + ( K - 1 ) * strideDSIGMA ] = d[ offsetD + ( jprev - 1 ) * strideD ];
		IDXP[ offsetIDXP + ( K - 1 ) * strideIDXP ] = jprev - 1;
	}

	// Label 100: Sort the singular values into DSIGMA.
	for ( j = 2; j <= N; j += 1 ) {
		jp = IDXP[ offsetIDXP + ( j - 1 ) * strideIDXP ] + 1;
		DSIGMA[ offsetDSIGMA + ( j - 1 ) * strideDSIGMA ] = d[ offsetD + ( jp - 1 ) * strideD ];
		VFW[ offsetVFW + ( j - 1 ) * strideVFW ] = VF[ offsetVF + ( jp - 1 ) * strideVF ];
		VLW[ offsetVLW + ( j - 1 ) * strideVLW ] = VL[ offsetVL + ( jp - 1 ) * strideVL ];
	}

	if ( icompq === 1 ) {
		for ( j = 2; j <= N; j += 1 ) {
			jp = IDXP[ offsetIDXP + ( j - 1 ) * strideIDXP ] + 1;
			// PERM(J) = IDXQ( IDX(JP)+1 ), less one if <= NLP1; idxj is the reference's 1-based value and PERM stores it 0-based:
			idxj = IDXQ[ offsetIDXQ + ( ( IDX[ offsetIDX + ( jp - 1 ) * strideIDX ] + 1 ) * strideIDXQ ) ] + 1;
			if ( idxj <= nlp1 ) {
				idxj -= 1;
			}
			PERM[ offsetPERM + ( j - 1 ) * stridePERM ] = idxj - 1;
		}
	}

	// The deflated singular values go back into the last N-K slots of D.
	if ( N - K > 0 ) {
		dcopy( N - K, DSIGMA, strideDSIGMA, offsetDSIGMA + K * strideDSIGMA, d, strideD, offsetD + K * strideD );
	}

	// Determine DSIGMA(1), DSIGMA(2), Z(1), VF(1), VL(1), VF(M), and VL(M).
	DSIGMA[ offsetDSIGMA ] = 0.0;
	const hlftol = tol / 2.0;
	if ( Math.abs( DSIGMA[ offsetDSIGMA + strideDSIGMA ] ) <= hlftol ) {
		DSIGMA[ offsetDSIGMA + strideDSIGMA ] = hlftol;
	}

	if ( M > N ) {
		z[ offsetZ ] = dlapy2( z1, z[ offsetZ + ( M - 1 ) * strideZ ] );
		if ( z[ offsetZ ] <= tol ) {
			cLocal = 1.0;
			sLocal = 0.0;
			z[ offsetZ ] = tol;
		} else {
			cLocal = z1 / z[ offsetZ ];
			sLocal = -z[ offsetZ + ( M - 1 ) * strideZ ] / z[ offsetZ ];
		}
		drot( 1, VF, strideVF, offsetVF + ( M - 1 ) * strideVF, VF, strideVF, offsetVF, cLocal, sLocal );
		drot( 1, VL, strideVL, offsetVL + ( M - 1 ) * strideVL, VL, strideVL, offsetVL, cLocal, sLocal );
	} else if ( Math.abs( z1 ) <= tol ) {
		z[ offsetZ ] = tol;
	} else {
		z[ offsetZ ] = z1;
	}

	// Restore Z, VF, and VL.
	if ( K - 1 > 0 ) {
		dcopy( K - 1, ZW, strideZW, offsetZW + strideZW, z, strideZ, offsetZ + strideZ );
	}
	if ( N - 1 > 0 ) {
		dcopy( N - 1, VFW, strideVFW, offsetVFW + strideVFW, VF, strideVF, offsetVF + strideVF );
		dcopy( N - 1, VLW, strideVLW, offsetVLW + strideVLW, VL, strideVL, offsetVL + strideVL );
	}

	k[ 0 ] = K;
	givptr[ 0 ] = givptrLocal;
	c[ 0 ] = cLocal;
	s[ 0 ] = sLocal;
	return 0;
}


// EXPORTS //

export default dlasd7;

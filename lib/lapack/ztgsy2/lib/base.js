/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, max-lines-per-function */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import zscal from '../../../blas/zscal/lib/base.js';
import zgetc2 from '../../zgetc2/lib/base.js';
import zgesc2 from '../../zgesc2/lib/base.js';
import zlatdf from '../../zlatdf/lib/base.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const RSCALAR = { 're': 0.0, 'im': 0.0 }; // real scalar argument: only .re is set, .im stays 0
const ALPHA = { 're': 0.0, 'im': 0.0 }; // alpha

const LDZ = 2;
const ONE = 1.0;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const RDSUM_OUT = new Float64Array( 1 );
const RDSCAL_OUT = new Float64Array( 1 );
const SCALV_ZTGSY2 = new Float64Array( 1 );

// Local work arrays Z(2,2), RHS(2), IPIV(2), JPIV(2), reused across calls: zeroed on every call
const Z_LOCAL = new Complex128Array( 4 ); // LDZ * LDZ
const RHS_LOCAL = new Complex128Array( 2 );
const IPIV_LOCAL = new Int32Array( 2 );
const JPIV_LOCAL = new Int32Array( 2 );
const Z_VIEW = reinterpret( Z_LOCAL, 0 );
const RHS_VIEW = reinterpret( RHS_LOCAL, 0 );


// MAIN //

/**
* Solves the generalized Sylvester equation for 1x1 or 2x2 subsystems.
*
* If TRANS = 'no-transpose', solves (1):
*
* ```text
* A*R - L*B = scale*C
* D*R - L*E = scale*F
* ```
*
* If TRANS = 'conjugate-transpose', solves (3):
*
* ```text
* A^H*R + D^H*L = scale*C
* -R*B^H - L*E^H = scale*F
* ```
*
* (A,D), (B,E), C, and F are M-by-M, N-by-N, M-by-N, M-by-N matrices.
* (A,D) and (B,E) must be in Schur form (upper triangular for complex).
*
* @private
* @param {('no-transpose'|'conjugate-transpose')} trans - 'no-transpose' or 'conjugate-transpose'
* @param {integer} ijob - 0: solve only; 2: solve + estimate DIF via zlatdf
* @param {NonNegativeInteger} M - number of rows in C, F, and order of (A,D)
* @param {NonNegativeInteger} N - number of columns in C, F, and order of (B,E)
* @param {Complex128Array} A - M-by-M upper triangular matrix
* @param {integer} strideA1 - stride of the first dimension of A (complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (complex elements)
* @param {Complex128Array} B - N-by-N upper triangular matrix
* @param {integer} strideB1 - stride of the first dimension of B (complex elements)
* @param {integer} strideB2 - stride of the second dimension of B (complex elements)
* @param {NonNegativeInteger} offsetB - starting index for B (complex elements)
* @param {Complex128Array} C - M-by-N right-hand side / solution
* @param {integer} strideC1 - stride of the first dimension of C (complex elements)
* @param {integer} strideC2 - stride of the second dimension of C (complex elements)
* @param {NonNegativeInteger} offsetC - starting index for C (complex elements)
* @param {Complex128Array} D - M-by-M upper triangular matrix
* @param {integer} strideD1 - stride of the first dimension of D (complex elements)
* @param {integer} strideD2 - stride of the second dimension of D (complex elements)
* @param {NonNegativeInteger} offsetD - starting index for D (complex elements)
* @param {Complex128Array} E - N-by-N upper triangular matrix
* @param {integer} strideE1 - stride of the first dimension of E (complex elements)
* @param {integer} strideE2 - stride of the second dimension of E (complex elements)
* @param {NonNegativeInteger} offsetE - starting index for E (complex elements)
* @param {Complex128Array} F - M-by-N right-hand side / solution
* @param {integer} strideF1 - stride of the first dimension of F (complex elements)
* @param {integer} strideF2 - stride of the second dimension of F (complex elements)
* @param {NonNegativeInteger} offsetF - starting index for F (complex elements)
* @param {Float64Array} scale - output: scale[0] is the scaling factor
* @param {Float64Array} rdsum - in/out: rdsum[0] (used when ijob > 0)
* @param {Float64Array} rdscal - in/out: rdscal[0] (used when ijob > 0)
* @returns {integer} info - 0 if successful, >0 from zgetc2
*/
function ztgsy2( trans, ijob, M, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, C, strideC1, strideC2, offsetC, D, strideD1, strideD2, offsetD, E, strideE1, strideE2, offsetE, F, strideF1, strideF2, offsetF, scale, rdsum, rdscal ) {
	const rdsumOut = RDSUM_OUT;
	const rdscalOut = RDSCAL_OUT;
	let scaloc, ierr, info, ic, jf, i, j, k;

	info = 0;
	ierr = 0;
	const notran = ( trans === 'no-transpose' );

	// Local work arrays (LDZ=2 for complex Schur form: only 1x1 blocks)
	const Z = Z_LOCAL;
	const RHS = RHS_LOCAL;
	const IPIV = IPIV_LOCAL;
	const JPIV = JPIV_LOCAL;
	Z_VIEW.fill( 0.0 );
	RHS_VIEW.fill( 0.0 );
	IPIV.fill( 0 );
	JPIV.fill( 0 );
	const SCALV = SCALV_ZTGSY2;

	// Reinterpret all Complex128Arrays as Float64Array views for element access
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const Cv = reinterpret( C, 0 );
	const Dv = reinterpret( D, 0 );
	const Ev = reinterpret( E, 0 );
	const Fv = reinterpret( F, 0 );
	const Rv = RHS_VIEW;

	// Convert complex strides/offsets to Float64 strides/offsets
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const sc1 = strideC1 * 2;
	const sc2 = strideC2 * 2;
	const sd1 = strideD1 * 2;
	const sd2 = strideD2 * 2;
	const se1 = strideE1 * 2;
	const se2 = strideE2 * 2;
	const sf1 = strideF1 * 2;
	const sf2 = strideF2 * 2;
	const oA = offsetA * 2;
	const oB = offsetB * 2;
	const oC = offsetC * 2;
	const oD = offsetD * 2;
	const oE = offsetE * 2;
	const oF = offsetF * 2;

	// Get Float64 view of Z
	const Zv = Z_VIEW;

	if ( notran ) {
		// Solve (1): A*R - L*B = scale*C, D*R - L*E = scale*F
		scale[ 0 ] = ONE;
		scaloc = ONE;

		for ( j = 0; j < N; j++ ) {
			for ( i = M - 1; i >= 0; i-- ) {
				// Build 2x2 complex system

				// Z(0,0) = A(i,i)
				ic = oA + ( i * sa1 ) + ( i * sa2 );
				Zv[ 0 ] = Av[ ic ];
				Zv[ 1 ] = Av[ ic + 1 ];

				// Z(1,0) = D(i,i)
				ic = oD + ( i * sd1 ) + ( i * sd2 );
				Zv[ 2 ] = Dv[ ic ];
				Zv[ 3 ] = Dv[ ic + 1 ];

				// Z(0,1) = -B(j,j)
				ic = oB + ( j * sb1 ) + ( j * sb2 );
				Zv[ 4 ] = -Bv[ ic ];
				Zv[ 5 ] = -Bv[ ic + 1 ];

				// Z(1,1) = -E(j,j)
				ic = oE + ( j * se1 ) + ( j * se2 );
				Zv[ 6 ] = -Ev[ ic ];
				Zv[ 7 ] = -Ev[ ic + 1 ];

				// RHS(0) = C(i,j)
				ic = oC + ( i * sc1 ) + ( j * sc2 );
				Rv[ 0 ] = Cv[ ic ];
				Rv[ 1 ] = Cv[ ic + 1 ];

				// RHS(1) = F(i,j)
				jf = oF + ( i * sf1 ) + ( j * sf2 );
				Rv[ 2 ] = Fv[ jf ];
				Rv[ 3 ] = Fv[ jf + 1 ];

				// Factor the 2x2 system
				ierr = zgetc2( LDZ, Z, 1, LDZ, 0, IPIV, 1, 0, JPIV, 1, 0 );
				if ( ierr > 0 ) {
					info = ierr;
				}

				if ( ijob === 0 ) {
					zgesc2( LDZ, Z, 1, LDZ, 0, RHS, 1, 0, IPIV, 1, 0, JPIV, 1, 0, SCALV );
					scaloc = SCALV[ 0 ];
					if ( scaloc !== ONE ) {
						for ( k = 0; k < N; k++ ) {
							RSCALAR.re = scaloc;
							zscal( M, RSCALAR, C, strideC1, offsetC + ( k * strideC2 ) );
							RSCALAR.re = scaloc;
							zscal( M, RSCALAR, F, strideF1, offsetF + ( k * strideF2 ) );
						}
						scale[ 0 ] *= scaloc;
					}
				} else {
					rdsumOut[ 0 ] = rdsum[ 0 ];
					rdscalOut[ 0 ] = rdscal[ 0 ];
					zlatdf( ijob, LDZ, Z, 1, LDZ, 0, RHS, 1, 0, rdsumOut, rdscalOut, IPIV, 1, 0, JPIV, 1, 0 );
					rdsum[ 0 ] = rdsumOut[ 0 ];
					rdscal[ 0 ] = rdscalOut[ 0 ];
				}

				// C(i,j) = RHS(0)
				ic = oC + ( i * sc1 ) + ( j * sc2 );
				Cv[ ic ] = Rv[ 0 ];
				Cv[ ic + 1 ] = Rv[ 1 ];

				// F(i,j) = RHS(1)
				jf = oF + ( i * sf1 ) + ( j * sf2 );
				Fv[ jf ] = Rv[ 2 ];
				Fv[ jf + 1 ] = Rv[ 3 ];

				// Update remaining rows: C(1:i-1,j) -= RHS(0) * A(1:i-1,i)
				if ( i > 0 ) {
					ALPHA.re = -Rv[ 0 ];
					ALPHA.im = -Rv[ 1 ];
					zaxpy( i, ALPHA, A, strideA1, offsetA + ( i * strideA2 ), C, strideC1, offsetC + ( j * strideC2 ) );
					zaxpy( i, ALPHA, D, strideD1, offsetD + ( i * strideD2 ), F, strideF1, offsetF + ( j * strideF2 ) );
				}

				// Update remaining columns
				if ( j < N - 1 ) {
					ALPHA.re = Rv[ 2 ];
					ALPHA.im = Rv[ 3 ];
					zaxpy( N - j - 1, ALPHA, B, strideB2, offsetB + ( j * strideB1 ) + ( ( j + 1 ) * strideB2 ), C, strideC2, offsetC + ( i * strideC1 ) + ( ( j + 1 ) * strideC2 ) );
					zaxpy( N - j - 1, ALPHA, E, strideE2, offsetE + ( j * strideE1 ) + ( ( j + 1 ) * strideE2 ), F, strideF2, offsetF + ( i * strideF1 ) + ( ( j + 1 ) * strideF2 ) );
				}
			}
		}
	} else {
		// Solve (3): conjugate-transposed system
		//   A^H*R + D^H*L = scale*C
		//   -R*B^H - L*E^H = scale*F
		scale[ 0 ] = ONE;
		scaloc = ONE;

		for ( i = 0; i < M; i++ ) {
			for ( j = N - 1; j >= 0; j-- ) {
				// Build 2x2 complex system (conjugate-transposed)

				// Z(0,0) = conj(A(i,i))
				ic = oA + ( i * sa1 ) + ( i * sa2 );
				Zv[ 0 ] = Av[ ic ];
				Zv[ 1 ] = -Av[ ic + 1 ];

				// Z(1,0) = -conj(B(j,j))
				ic = oB + ( j * sb1 ) + ( j * sb2 );
				Zv[ 2 ] = -Bv[ ic ];
				Zv[ 3 ] = Bv[ ic + 1 ];

				// Z(0,1) = conj(D(i,i))
				ic = oD + ( i * sd1 ) + ( i * sd2 );
				Zv[ 4 ] = Dv[ ic ];
				Zv[ 5 ] = -Dv[ ic + 1 ];

				// Z(1,1) = -conj(E(j,j))
				ic = oE + ( j * se1 ) + ( j * se2 );
				Zv[ 6 ] = -Ev[ ic ];
				Zv[ 7 ] = Ev[ ic + 1 ];

				// RHS(0) = C(i,j)
				ic = oC + ( i * sc1 ) + ( j * sc2 );
				Rv[ 0 ] = Cv[ ic ];
				Rv[ 1 ] = Cv[ ic + 1 ];

				// RHS(1) = F(i,j)
				jf = oF + ( i * sf1 ) + ( j * sf2 );
				Rv[ 2 ] = Fv[ jf ];
				Rv[ 3 ] = Fv[ jf + 1 ];

				// Factor the 2x2 system
				ierr = zgetc2( LDZ, Z, 1, LDZ, 0, IPIV, 1, 0, JPIV, 1, 0 );
				if ( ierr > 0 ) {
					info = ierr;
				}

				zgesc2( LDZ, Z, 1, LDZ, 0, RHS, 1, 0, IPIV, 1, 0, JPIV, 1, 0, SCALV );
				scaloc = SCALV[ 0 ];
				if ( scaloc !== ONE ) {
					for ( k = 0; k < N; k++ ) {
						RSCALAR.re = scaloc;
						zscal( M, RSCALAR, C, strideC1, offsetC + ( k * strideC2 ) );
						RSCALAR.re = scaloc;
						zscal( M, RSCALAR, F, strideF1, offsetF + ( k * strideF2 ) );
					}
					scale[ 0 ] *= scaloc;
				}

				// C(i,j) = RHS(0)
				ic = oC + ( i * sc1 ) + ( j * sc2 );
				Cv[ ic ] = Rv[ 0 ];
				Cv[ ic + 1 ] = Rv[ 1 ];

				// F(i,j) = RHS(1)
				jf = oF + ( i * sf1 ) + ( j * sf2 );
				Fv[ jf ] = Rv[ 2 ];
				Fv[ jf + 1 ] = Rv[ 3 ];

				// Update: F(i, 1:j-1) += RHS(0)*conj(B(k,j)) + RHS(1)*conj(E(k,j))
				for ( k = 0; k < j; k++ ) {
					jf = oF + ( i * sf1 ) + ( k * sf2 );

					// conj(B(k,j))
					ic = oB + ( k * sb1 ) + ( j * sb2 );

					// F(i,k) += RHS(0) * conj(B(k,j))
					Fv[ jf ] += ( (Rv[ 0 ] * Bv[ ic ]) + (Rv[ 1 ] * Bv[ ic + 1 ]) );
					Fv[ jf + 1 ] += ( -(Rv[ 0 ] * Bv[ ic + 1 ]) + (Rv[ 1 ] * Bv[ ic ]) );

					// F(i,k) += RHS(1) * conj(E(k,j))
					ic = oE + ( k * se1 ) + ( j * se2 );
					Fv[ jf ] += ( (Rv[ 2 ] * Ev[ ic ]) + (Rv[ 3 ] * Ev[ ic + 1 ]) );
					Fv[ jf + 1 ] += ( -(Rv[ 2 ] * Ev[ ic + 1 ]) + (Rv[ 3 ] * Ev[ ic ]) );
				}

				// Update: C(i+1:M, j) -= conj(A(i,k))*RHS(0) + conj(D(i,k))*RHS(1)
				for ( k = i + 1; k < M; k++ ) {
					ic = oC + ( k * sc1 ) + ( j * sc2 );

					// conj(A(i,k)) * RHS(0)
					jf = oA + ( i * sa1 ) + ( k * sa2 );
					Cv[ ic ] -= ( (Av[ jf ] * Rv[ 0 ]) + (Av[ jf + 1 ] * Rv[ 1 ]) );
					Cv[ ic + 1 ] -= ( -(Av[ jf + 1 ] * Rv[ 0 ]) + (Av[ jf ] * Rv[ 1 ]) );

					// conj(D(i,k)) * RHS(1)
					jf = oD + ( i * sd1 ) + ( k * sd2 );
					Cv[ ic ] -= ( (Dv[ jf ] * Rv[ 2 ]) + (Dv[ jf + 1 ] * Rv[ 3 ]) );
					Cv[ ic + 1 ] -= ( -(Dv[ jf + 1 ] * Rv[ 2 ]) + (Dv[ jf ] * Rv[ 3 ]) );
				}
			}
		}
	}

	return info;
}


// EXPORTS //

export default ztgsy2;

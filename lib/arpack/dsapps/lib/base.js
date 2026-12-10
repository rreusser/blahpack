/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from ARPACK (arpack-ng 3.9.1), Copyright (c) 1996-2008 Rice
* University. Developed by D.C. Sorensen, R.B. Lehoucq, C. Yang, and
* K. Maschhoff, under the BSD-3-Clause license. See LICENSE.txt in the
* repository root for the full license text and upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements */

// MODULES //

import daxpy from '../../../blas/daxpy/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import dgemv from '../../../blas/dgemv/lib/base.js';
import dlartg from '../../../lapack/dlartg/lib/base.js';
import dlaset from '../../../lapack/dlaset/lib/base.js';
import dlamch from '../../../lapack/dlamch/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const C_OUT = new Float64Array( 1 );
const S_OUT = new Float64Array( 1 );
const R_OUT = new Float64Array( 1 );


// MAIN //

/**
* Applies `np` implicit shifts to the symmetric Arnoldi/Lanczos factorization via bulge chasing.
*
* ## Notes
*
* -   Given the Arnoldi factorization `A*V_{k} - V_{k}*H_{k} = r_{k+p}*e_{k+p}^T`, applies `np` shifts implicitly, producing the updated factorization `A*VNEW_{k} - VNEW_{k}*HNEW_{k} = rnew_{k}*e_{k}^T`, where the accumulated orthogonal transformation `Q` (order `kev+np`) is the product of the bulge-chasing rotations.
* -   `H` is stored in the ARPACK 2-column layout: the second column (index 1) holds the main diagonal, and the first column (index 0, rows 1..kev+np-1) holds the subdiagonal. The subdiagonal elements are assumed non-negative on input and are enforced non-negative on output.
* -   On exit, the updated Arnoldi vectors are in the first `kev` columns of `V`, the updated tridiagonal matrix is in the leading `kev` submatrix of `H`, and `resid` is the updated residual vector. `Q` and `workd` are workspace; `workd` must have at least `2*n` elements.
*
* @private
* @param {NonNegativeInteger} n - problem size (dimension of the matrix `A`)
* @param {NonNegativeInteger} kev - number of wanted eigenvalues; on exit, the order of the updated factorization
* @param {NonNegativeInteger} np - number of implicit shifts to apply
* @param {Float64Array} shift - shifts to apply (length `np`)
* @param {integer} strideShift - stride length for `shift`
* @param {NonNegativeInteger} offsetShift - starting index for `shift`
* @param {Float64Array} v - Arnoldi vectors, `n` by `kev+np`
* @param {integer} strideV1 - stride of the first (row) dimension of `v`
* @param {integer} strideV2 - stride of the second (column) dimension of `v`
* @param {NonNegativeInteger} offsetV - starting index for `v`
* @param {Float64Array} h - symmetric tridiagonal matrix in 2-column layout (subdiagonal in column 0, diagonal in column 1), `kev+np` by 2
* @param {integer} strideH1 - stride of the first (row) dimension of `h`
* @param {integer} strideH2 - stride of the second (column) dimension of `h`
* @param {NonNegativeInteger} offsetH - starting index for `h`
* @param {Float64Array} resid - residual vector (length `n`); updated in place
* @param {integer} strideResid - stride length for `resid`
* @param {NonNegativeInteger} offsetResid - starting index for `resid`
* @param {Float64Array} q - workspace to accumulate the rotations, `kev+np` by `kev+np`
* @param {integer} strideQ1 - stride of the first (row) dimension of `q`
* @param {integer} strideQ2 - stride of the second (column) dimension of `q`
* @param {NonNegativeInteger} offsetQ - starting index for `q`
* @param {Float64Array} workd - workspace array (length >= `2*n`)
* @param {integer} strideWorkd - stride length for `workd`
* @param {NonNegativeInteger} offsetWorkd - starting index for `workd`
* @returns {Float64Array}
*
* @example
* import dsapps from '@rreusser/blahpack/arpack/dsapps';
*
* var n = 5;
* var kev = 2;
* var np = 1;
* var kplusp = kev + np;
*
* var v = new Float64Array( n * kplusp );
* var i;
* for ( i = 0; i < v.length; i++ ) {
*     v[ i ] = ( i + 1 ) * 0.1;
* }
*
* var h = new Float64Array( kplusp * 2 );
* h[ kplusp ] = 3.0; // diagonal entries
* h[ kplusp + 1 ] = 1.0;
* h[ kplusp + 2 ] = 2.0;
* h[ 1 ] = 1.0; // subdiagonal entries
* h[ 2 ] = 0.5;
*
* var resid = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0 ] );
* var shift = new Float64Array( [ 1.75 ] );
* var q = new Float64Array( kplusp * kplusp );
* var workd = new Float64Array( 2 * n );
*
* dsapps.strided( n, kev, np, shift, 1, 0, v, 1, n, 0, h, 1, kplusp, 0, resid, 1, 0, q, 1, kplusp, 0, workd, 1, 0 );
*/
function dsapps( n, kev, np, shift, strideShift, offsetShift, v, strideV1, strideV2, offsetV, h, strideH1, strideH2, offsetH, resid, strideResid, offsetResid, q, strideQ1, strideQ2, offsetQ, workd, strideWorkd, offsetWorkd ) {
	const cOut = C_OUT;
	const sOut = S_OUT;
	const rOut = R_OUT;
	let istart, itop, iend, big, a1, a2, a3, a4, jj, c, f, g, i, j, r, s;

	// 1-based ii, col: oH + ( ii * strideH1 ) + ( col * strideH2 )
	const oH = offsetH - strideH1 - strideH2;

	// 1-based ii, jx: oQ + ( ii * strideQ1 ) + ( jx * strideQ2 )
	const oQ = offsetQ - strideQ1 - strideQ2;

	// 1-based ii, jx: oV + ( ii * strideV1 ) + ( jx * strideV2 )
	const oV = offsetV - strideV1 - strideV2;

	const epsmch = dlamch( 'epsilon' );
	itop = 1;

	const kplusp = kev + np;

	// Initialize Q to the identity matrix of order kplusp used to accumulate the rotations.
	dlaset( 'all', kplusp, kplusp, 0.0, 1.0, q, strideQ1, strideQ2, offsetQ );

	// Quick return if there are no shifts to apply.
	if ( np === 0 ) {
		return q;
	}

	// Apply the np shifts implicitly. Apply each shift to the whole matrix and not just to the submatrix from which it comes.
	for ( jj = 1; jj <= np; jj++ ) {
		istart = itop;

		// Chase the bulge; the block may split into subblocks handled by successive passes of this loop.
		for ( ; ; ) {
			// The following scan exits early if we encounter a negligible off-diagonal element (deflation).
			iend = kplusp;
			for ( i = istart; i <= kplusp - 1; i++ ) {
				big = Math.abs( h[ oH + ( i * strideH1 ) + ( 2 * strideH2 ) ] ) + Math.abs( h[ oH + ( ( i + 1 ) * strideH1 ) + ( 2 * strideH2 ) ] );
				if ( h[ oH + ( ( i + 1 ) * strideH1 ) + strideH2 ] <= epsmch * big ) {
					h[ oH + ( ( i + 1 ) * strideH1 ) + strideH2 ] = 0.0;
					iend = i;
					break;
				}
			}
			if ( istart < iend ) {
				// Construct the plane rotation that attempts to drive h(istart+1,1) to zero.
				f = h[ oH + ( istart * strideH1 ) + ( 2 * strideH2 ) ] - shift[ offsetShift + ( ( jj - 1 ) * strideShift ) ];
				g = h[ oH + ( ( istart + 1 ) * strideH1 ) + strideH2 ];
				dlartg( f, g, cOut, sOut, rOut );
				c = cOut[ 0 ];
				s = sOut[ 0 ];
				r = rOut[ 0 ];

				// Apply the rotation to the left and right of H, creating a "bulge".
				a1 = ( c * h[ oH + ( istart * strideH1 ) + ( 2 * strideH2 ) ] ) + ( s * h[ oH + ( ( istart + 1 ) * strideH1 ) + strideH2 ] );
				a2 = ( c * h[ oH + ( ( istart + 1 ) * strideH1 ) + strideH2 ] ) + ( s * h[ oH + ( ( istart + 1 ) * strideH1 ) + ( 2 * strideH2 ) ] );
				a4 = ( c * h[ oH + ( ( istart + 1 ) * strideH1 ) + ( 2 * strideH2 ) ] ) - ( s * h[ oH + ( ( istart + 1 ) * strideH1 ) + strideH2 ] );
				a3 = ( c * h[ oH + ( ( istart + 1 ) * strideH1 ) + strideH2 ] ) - ( s * h[ oH + ( istart * strideH1 ) + ( 2 * strideH2 ) ] );
				h[ oH + ( istart * strideH1 ) + ( 2 * strideH2 ) ] = ( c * a1 ) + ( s * a2 );
				h[ oH + ( ( istart + 1 ) * strideH1 ) + ( 2 * strideH2 ) ] = ( c * a4 ) - ( s * a3 );
				h[ oH + ( ( istart + 1 ) * strideH1 ) + strideH2 ] = ( c * a3 ) + ( s * a4 );

				// Accumulate the rotation in the matrix Q; Q <- Q*G.
				for ( j = 1; j <= Math.min( istart + jj, kplusp ); j++ ) {
					a1 = ( c * q[ oQ + ( j * strideQ1 ) + ( istart * strideQ2 ) ] ) + ( s * q[ oQ + ( j * strideQ1 ) + ( ( istart + 1 ) * strideQ2 ) ] );
					q[ oQ + ( j * strideQ1 ) + ( ( istart + 1 ) * strideQ2 ) ] = ( -s * q[ oQ + ( j * strideQ1 ) + ( istart * strideQ2 ) ] ) + ( c * q[ oQ + ( j * strideQ1 ) + ( ( istart + 1 ) * strideQ2 ) ] );
					q[ oQ + ( j * strideQ1 ) + ( istart * strideQ2 ) ] = a1;
				}

				// Chase the bulge created above down the tridiagonal.
				for ( i = istart + 1; i <= iend - 1; i++ ) {
					// Construct the plane rotation that zeros the i-th bulge created by the previous rotation.
					f = h[ oH + ( i * strideH1 ) + strideH2 ];
					g = s * h[ oH + ( ( i + 1 ) * strideH1 ) + strideH2 ];

					// Final update with the previous rotation.
					h[ oH + ( ( i + 1 ) * strideH1 ) + strideH2 ] = c * h[ oH + ( ( i + 1 ) * strideH1 ) + strideH2 ];
					dlartg( f, g, cOut, sOut, rOut );
					c = cOut[ 0 ];
					s = sOut[ 0 ];
					r = rOut[ 0 ];

					// Keep the first iend-2 off-diagonal elements of H non-negative.
					if ( r < 0.0 ) {
						r = -r;
						c = -c;
						s = -s;
					}

					// Apply the rotation to the left and right of H.
					h[ oH + ( i * strideH1 ) + strideH2 ] = r;

					a1 = ( c * h[ oH + ( i * strideH1 ) + ( 2 * strideH2 ) ] ) + ( s * h[ oH + ( ( i + 1 ) * strideH1 ) + strideH2 ] );
					a2 = ( c * h[ oH + ( ( i + 1 ) * strideH1 ) + strideH2 ] ) + ( s * h[ oH + ( ( i + 1 ) * strideH1 ) + ( 2 * strideH2 ) ] );
					a3 = ( c * h[ oH + ( ( i + 1 ) * strideH1 ) + strideH2 ] ) - ( s * h[ oH + ( i * strideH1 ) + ( 2 * strideH2 ) ] );
					a4 = ( c * h[ oH + ( ( i + 1 ) * strideH1 ) + ( 2 * strideH2 ) ] ) - ( s * h[ oH + ( ( i + 1 ) * strideH1 ) + strideH2 ] );

					h[ oH + ( i * strideH1 ) + ( 2 * strideH2 ) ] = ( c * a1 ) + ( s * a2 );
					h[ oH + ( ( i + 1 ) * strideH1 ) + ( 2 * strideH2 ) ] = ( c * a4 ) - ( s * a3 );
					h[ oH + ( ( i + 1 ) * strideH1 ) + strideH2 ] = ( c * a3 ) + ( s * a4 );

					// Accumulate the rotation in the matrix Q; Q <- Q*G.
					for ( j = 1; j <= Math.min( i + jj, kplusp ); j++ ) {
						a1 = ( c * q[ oQ + ( j * strideQ1 ) + ( i * strideQ2 ) ] ) + ( s * q[ oQ + ( j * strideQ1 ) + ( ( i + 1 ) * strideQ2 ) ] );
						q[ oQ + ( j * strideQ1 ) + ( ( i + 1 ) * strideQ2 ) ] = ( -s * q[ oQ + ( j * strideQ1 ) + ( i * strideQ2 ) ] ) + ( c * q[ oQ + ( j * strideQ1 ) + ( ( i + 1 ) * strideQ2 ) ] );
						q[ oQ + ( j * strideQ1 ) + ( i * strideQ2 ) ] = a1;
					}
				}
			}

			// Update the block pointer.
			istart = iend + 1;

			// Make sure that h(iend,1) is non-negative; if not, negate it and the last column of Q.
			if ( h[ oH + ( iend * strideH1 ) + strideH2 ] < 0.0 ) {
				h[ oH + ( iend * strideH1 ) + strideH2 ] = -h[ oH + ( iend * strideH1 ) + strideH2 ];
				dscal( kplusp, -1.0, q, strideQ1, oQ + strideQ1 + ( iend * strideQ2 ) );
			}

			// Apply the same shift to the next block if there is any.
			if ( iend < kplusp ) {
				continue;
			}
			break;
		}

		// Check if we can increase the start of the block.
		for ( i = itop; i <= kplusp - 1; i++ ) {
			if ( h[ oH + ( ( i + 1 ) * strideH1 ) + strideH2 ] > 0.0 ) {
				break;
			}
			itop += 1;
		}
	}

	// All shifts have been applied. Check for more possible deflation that might occur after the last shift is applied.
	for ( i = itop; i <= kplusp - 1; i++ ) {
		big = Math.abs( h[ oH + ( i * strideH1 ) + ( 2 * strideH2 ) ] ) + Math.abs( h[ oH + ( ( i + 1 ) * strideH1 ) + ( 2 * strideH2 ) ] );
		if ( h[ oH + ( ( i + 1 ) * strideH1 ) + strideH2 ] <= epsmch * big ) {
			h[ oH + ( ( i + 1 ) * strideH1 ) + strideH2 ] = 0.0;
		}
	}

	// Compute the (kev+1)-st column of (V*Q) and temporarily store the result in workd(n+1:2*n). Not necessary if h(kev+1,1) = 0.
	if ( h[ oH + ( ( kev + 1 ) * strideH1 ) + strideH2 ] > 0.0 ) {
		dgemv( 'no-transpose', n, kplusp, 1.0, v, strideV1, strideV2, offsetV, q, strideQ1, oQ + strideQ1 + ( ( kev + 1 ) * strideQ2 ), 0.0, workd, strideWorkd, offsetWorkd + ( n * strideWorkd ) );
	}

	// Compute columns 1 to kev of (V*Q) in backward order, taking advantage that Q is upper triangular with lower bandwidth np. Place results in v(:,kplusp-kev+1:kplusp) temporarily.
	for ( i = 1; i <= kev; i++ ) {
		dgemv( 'no-transpose', n, kplusp - i + 1, 1.0, v, strideV1, strideV2, offsetV, q, strideQ1, oQ + strideQ1 + ( ( kev - i + 1 ) * strideQ2 ), 0.0, workd, strideWorkd, offsetWorkd );
		dcopy( n, workd, strideWorkd, offsetWorkd, v, strideV1, oV + strideV1 + ( ( kplusp - i + 1 ) * strideV2 ) );
	}

	// Move v(:,kplusp-kev+1:kplusp) into v(:,1:kev).
	for ( i = 1; i <= kev; i++ ) {
		dcopy( n, v, strideV1, oV + strideV1 + ( ( np + i ) * strideV2 ), v, strideV1, oV + strideV1 + ( i * strideV2 ) );
	}

	// Copy the (kev+1)-st column of (V*Q) into the appropriate place if h(kev+1,1) != 0.
	if ( h[ oH + ( ( kev + 1 ) * strideH1 ) + strideH2 ] > 0.0 ) {
		dcopy( n, workd, strideWorkd, offsetWorkd + ( n * strideWorkd ), v, strideV1, oV + strideV1 + ( ( kev + 1 ) * strideV2 ) );
	}

	// Update the residual vector: r <- sigmak*r + betak*v(:,kev+1).
	dscal( n, q[ oQ + ( kplusp * strideQ1 ) + ( kev * strideQ2 ) ], resid, strideResid, offsetResid );
	if ( h[ oH + ( ( kev + 1 ) * strideH1 ) + strideH2 ] > 0.0 ) {
		daxpy( n, h[ oH + ( ( kev + 1 ) * strideH1 ) + strideH2 ], v, strideV1, oV + strideV1 + ( ( kev + 1 ) * strideV2 ), resid, strideResid, offsetResid );
	}
	return q;
}


// EXPORTS //

export default dsapps;

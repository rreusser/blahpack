// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhetf2 from './../lib/strided.js';

// FIXTURES //

import upper_4x4 from './fixtures/upper_4x4.json' with { type: 'json' };
import lower_4x4 from './fixtures/lower_4x4.json' with { type: 'json' };
import n1 from './fixtures/n1.json' with { type: 'json' };
import singular_upper from './fixtures/singular_upper.json' with { type: 'json' };
import lower_6x6 from './fixtures/lower_6x6.json' with { type: 'json' };
import upper_5x5_2x2 from './fixtures/upper_5x5_2x2.json' with { type: 'json' };
import dlapy2_upper_3x3 from './fixtures/dlapy2_upper_3x3.json' with { type: 'json' };
import dlapy2_lower_3x3 from './fixtures/dlapy2_lower_3x3.json' with { type: 'json' };
import { assertReference } from '../../../../test/harness/exact.js';
import zhetf2_signed_zeros_upper from './fixtures/zhetf2_signed_zeros_upper.json' with { type: 'json' };
import zhetf2_signed_zeros_lower from './fixtures/zhetf2_signed_zeros_lower.json' with { type: 'json' };
import offcol_rowmax_upper from './fixtures/offcol_rowmax_upper.json' with { type: 'json' };
import offcol_rowmax_lower from './fixtures/offcol_rowmax_lower.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch (' + actual.length + ' vs ' + expected.length + ')' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Convert Fortran IPIV (1-based) to JS IPIV (0-based).
* Positive values: subtract 1
* Negative values: stay the same (already encodes ~(p-1))
*/
function convertIPIV( fipiv ) {
	const out = [];
	let i;
	for ( i = 0; i < fipiv.length; i++ ) {
		if ( fipiv[ i ] > 0 ) {
			out.push( fipiv[ i ] - 1 );
		} else {
			out.push( fipiv[ i ] );
		}
	}
	return out;
}

/**
* Extract packed column-major submatrix from Fortran output.
* Fortran stores NxN in LDA-strided columns. We need N*N interleaved re/im.
*
* @param {Array} data - fixture A array (2*LDA*ncols interleaved re/im)
* @param {integer} n - matrix dimension
* @param {integer} lda - leading dimension in Fortran (NMAX)
* @returns {Array} n*n*2 interleaved re/im values
*/
function extractSubmatrix( data, n, lda ) {
	const out = [];
	let i, j;
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i < n; i++ ) {
			out.push( data[ (j * lda * 2) + (i * 2) ] );
			out.push( data[ (j * lda * 2) + (i * 2) + 1 ] );
		}
	}
	return out;
}

// TESTS //

test( 'zhetf2: upper_4x4 (1x1 pivots only)', function t() {

	const tc = upper_4x4;
	const n = 4;

	// Column-major upper Hermitian 4x4 in N x N storage (no LDA padding)
	// Upper triangle:
	// (4,0)    (1,2)    (3,-1)   (0.5,0.5)
	//          (5,0)    (2,1)    (1,-2)
	//                   (7,0)    (3,0)
	//                            (6,0)
	const A = new Complex128Array([
		4, 0,    0, 0,    0, 0,    0, 0,     // col 0
		1, 2,    5, 0,    0, 0,    0, 0,     // col 1
		3, -1,   2, 1,    7, 0,    0, 0,     // col 2
		0.5, 0.5, 1, -2,  3, 0,    6, 0      // col 3
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.equal( info, tc.info );

	const expected = extractSubmatrix( tc.A, n, 6 );
	const Av = reinterpret( A, 0 );
	assertArrayClose( Array.from( Av ), expected, 1e-13, 'A' );

	assert.deepEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ) );
});

test( 'zhetf2: lower_4x4 (1x1 pivots, lower triangle)', function t() {

	const tc = lower_4x4;
	const n = 4;

	// Lower Hermitian 4x4:
	// (4,0)
	// (1,-2)   (5,0)
	// (3,1)    (2,-1)   (7,0)
	// (0.5,-0.5) (1,2)  (3,0)    (6,0)
	const A = new Complex128Array([
		4, 0,    1, -2,   3, 1,    0.5, -0.5,   // col 0
		0, 0,    5, 0,    2, -1,   1, 2,         // col 1
		0, 0,    0, 0,    7, 0,    3, 0,         // col 2
		0, 0,    0, 0,    0, 0,    6, 0          // col 3
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'lower', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.equal( info, tc.info );

	const expected = extractSubmatrix( tc.A, n, 6 );
	const Av = reinterpret( A, 0 );
	assertArrayClose( Array.from( Av ), expected, 1e-13, 'A' );

	assert.deepEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ) );
});

test( 'zhetf2: n0 (quick return)', function t() {

	const A = new Complex128Array( 0 );
	const IPIV = new Int32Array( 0 );

	const info = zhetf2( 'upper', 0, A, 1, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0 );
});

test( 'zhetf2: n1 (single element)', function t() {

	const tc = n1;

	const A = new Complex128Array([ 3.0, 0.0 ]);
	const IPIV = new Int32Array( 1 );

	const info = zhetf2( 'upper', 1, A, 1, 1, 0, IPIV, 1, 0 );

	assert.equal( info, tc.info );
	const Av = reinterpret( A, 0 );
	assertArrayClose( Array.from( Av ), tc.A, 1e-14, 'A' );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ) );
});

test( 'zhetf2: singular_upper (zero diagonal)', function t() {

	const tc = singular_upper;
	const n = 3;

	// Upper 3x3 with zero diagonal element at (0,0):
	// (0,0)   (1,1)   (2,0)
	//         (3,0)   (1,1)
	//                 (2,0)
	const A = new Complex128Array([
		0, 0,    0, 0,   0, 0,       // col 0
		1, 1,    3, 0,   0, 0,       // col 1
		2, 0,    1, 1,   2, 0        // col 2
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );

	// Note: Fortran fixture says info=0 but let's check the actual result
	assert.equal( info, tc.info );

	const expected = extractSubmatrix( tc.A, n, 6 );
	const Av = reinterpret( A, 0 );
	assertArrayClose( Array.from( Av ), expected, 1e-13, 'A' );

	assert.deepEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ) );
});

test( 'zhetf2: lower_6x6 (2x2 pivots)', function t() {

	const tc = lower_6x6;
	const n = 6;

	// Lower Hermitian 6x6 with small diagonals to force 2x2 pivoting
	const A = new Complex128Array([
		// col 0
		0.01, 0,  5, -1,  1, 1,  0.5, -0.5,  2, 0,  1, -1,
		// col 1
		0, 0,  0.02, 0,  2, -1,  1, 1,  1.5, -0.5,  0, -3,
		// col 2
		0, 0,  0, 0,  8, 0,  3, 0,  0, 2,  1, 0,
		// col 3
		0, 0,  0, 0,  0, 0,  7, 0,  1, 0.5,  2, -2,
		// col 4
		0, 0,  0, 0,  0, 0,  0, 0,  6, 0,  0.5, 1,
		// col 5
		0, 0,  0, 0,  0, 0,  0, 0,  0, 0,  5, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'lower', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.equal( info, tc.info );

	const expected = extractSubmatrix( tc.A, n, 6 );
	const Av = reinterpret( A, 0 );
	assertArrayClose( Array.from( Av ), expected, 1e-13, 'A' );

	assert.deepEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ) );
});

test( 'zhetf2: upper with 2x2 pivots', function t() {
	// Upper Hermitian 4x4 with small diag to force 2x2 pivoting
	// Make (3,3) small and off-diag large

	const n = 4;

	const A = new Complex128Array([
		// col 0
		0.01, 0,  0, 0,  0, 0,  0, 0,
		// col 1
		5, 1,  0.02, 0,  0, 0,  0, 0,
		// col 2
		1, -1,  2, 1,  8, 0,  0, 0,
		// col 3
		0.5, 0.5,  1, -1,  3, 0,  7, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );

	// Just verify it runs without error and returns valid info
	assert.ok( info >= 0, 'info should be non-negative' );
	// Verify IPIV entries are valid
	let i;
	for ( i = 0; i < n; i++ ) {
		if ( IPIV[ i ] >= 0 ) {
			assert.ok( IPIV[ i ] < n, 'IPIV[' + i + '] should be < n' );
		}
	}
});

test( 'zhetf2: lower n=1', function t() {

	const A = new Complex128Array([ 5.0, 0.0 ]);
	const IPIV = new Int32Array( 1 );

	const info = zhetf2( 'lower', 1, A, 1, 1, 0, IPIV, 1, 0 );

	assert.equal( info, 0 );
	const Av = reinterpret( A, 0 );
	assertClose( Av[ 0 ], 5.0, 1e-14, 'A(0,0) real' );
	assertClose( Av[ 1 ], 0.0, 1e-14, 'A(0,0) imag' );
	assert.equal( IPIV[ 0 ], 0 );
});

test( 'zhetf2: upper n=2 with interchange', function t() {
	// 2x2 upper Hermitian where off-diag is large relative to diag
	// Forces 1x1 pivot with interchange

	const n = 2;

	// A = [ 0.01  5+i ]
	//     [       8   ]
	const A = new Complex128Array([
		0.01, 0,  0, 0,     // col 0
		5, 1,     8, 0      // col 1
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.equal( info, 0 );
});

test( 'zhetf2: lower n=2 with interchange', function t() {

	const n = 2;

	// A = [ 0.01       ]
	//     [ 5-i   8    ]
	const A = new Complex128Array([
		0.01, 0,  5, -1,    // col 0
		0, 0,     8, 0      // col 1
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'lower', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.equal( info, 0 );
});

test( 'zhetf2: NaN in diagonal triggers info > 0', function t() {

	const n = 2;

	const A = new Complex128Array([
		NaN, 0,  0, 0,
		1, 1,    3, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.ok( info > 0, 'NaN on diagonal should produce info > 0' );
});

test( 'zhetf2: upper 3x3 all 1x1 pivots (diag dominant)', function t() {

	const n = 3;

	// Diagonally dominant upper Hermitian
	const A = new Complex128Array([
		10, 0,   0, 0,    0, 0,     // col 0
		1, 1,    10, 0,   0, 0,     // col 1
		0.5, -0.5, 1, 0,  10, 0    // col 2
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.equal( info, 0 );
	// All diagonal pivots (no interchange)
	assert.equal( IPIV[ 0 ], 0 );
	assert.equal( IPIV[ 1 ], 1 );
	assert.equal( IPIV[ 2 ], 2 );
});

test( 'zhetf2: lower 3x3 all 1x1 pivots (diag dominant)', function t() {

	const n = 3;

	// Diagonally dominant lower Hermitian
	const A = new Complex128Array([
		10, 0,   1, -1,   0.5, 0.5,  // col 0
		0, 0,    10, 0,   1, 0,      // col 1
		0, 0,    0, 0,    10, 0      // col 2
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'lower', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.equal( info, 0 );
	assert.equal( IPIV[ 0 ], 0 );
	assert.equal( IPIV[ 1 ], 1 );
	assert.equal( IPIV[ 2 ], 2 );
});

test( 'zhetf2: lower singular (zero column)', function t() {

	const n = 3;

	// Lower 3x3 with zero first column -> singular
	const A = new Complex128Array([
		0, 0,  0, 0,  0, 0,     // col 0
		0, 0,  3, 0,  1, -1,    // col 1
		0, 0,  0, 0,  2, 0      // col 2
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'lower', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.ok( info > 0, 'singular matrix should produce info > 0' );
});

test( 'zhetf2: upper 5x5 mixed pivots', function t() {
	// 5x5 upper with small diags to trigger 2x2 and 1x1 pivots
	let i;

	const n = 5;

	const A = new Complex128Array([
		// col 0
		0.01, 0,  0, 0,  0, 0,  0, 0,  0, 0,
		// col 1
		5, 1,  0.02, 0,  0, 0,  0, 0,  0, 0,
		// col 2
		1, -1,  2, 1,  10, 0,  0, 0,  0, 0,
		// col 3
		0.5, 0.5,  1, -1,  0.3, 0.3,  9, 0,  0, 0,
		// col 4
		0.1, 0.1,  0.2, -0.2,  1, 0,  2, 1,  8, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.ok( info >= 0, 'info should be non-negative' );
	for ( i = 0; i < n; i++ ) {
		if ( IPIV[ i ] >= 0 ) {
			assert.ok( IPIV[ i ] < n, 'IPIV[' + i + '] valid' );
		}
	}
});

test( 'zhetf2: lower 5x5 mixed pivots', function t() {

	const n = 5;

	const A = new Complex128Array([
		// col 0
		0.01, 0,  5, -1,  1, 1,  0.5, -0.5,  0.1, -0.1,
		// col 1
		0, 0,  0.02, 0,  2, -1,  1, 1,  0.2, 0.2,
		// col 2
		0, 0,  0, 0,  10, 0,  0.3, -0.3,  1, 0,
		// col 3
		0, 0,  0, 0,  0, 0,  9, 0,  2, -1,
		// col 4
		0, 0,  0, 0,  0, 0,  0, 0,  8, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'lower', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.ok( info >= 0, 'info should be non-negative' );
});

test( 'zhetf2: upper with kp !== kk and kstep === 2 swap', function t() {
	// Force the code path where kstep=2 AND kp != kk in upper triangle
	// Need: small A(k,k) and A(k-1,k-1), large off-diagonal A(imax,k)
	// AND |A(imax,imax)| < ALPHA*rowmax

	const n = 4;

	// Upper Hermitian with very small top-left to force 2x2 pivot with interchange
	const A = new Complex128Array([
		// col 0
		0.001, 0,  0, 0,  0, 0,  0, 0,
		// col 1
		0.001, 0.001, 0.001, 0,  0, 0,  0, 0,
		// col 2
		10, 1,  10, -1,  0.001, 0,  0, 0,
		// col 3
		1, 0.5,  1, -0.5,  5, 1,  20, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );
	assert.ok( info >= 0 );
});

test( 'zhetf2: lower 4x4 with kp !== kk and kstep === 2', function t() {
	// Force 2x2 pivot with interchange in lower triangle

	const n = 4;

	const A = new Complex128Array([
		// col 0
		0.001, 0,  0.001, -0.001,  10, -1,  1, -0.5,
		// col 1
		0, 0,  0.001, 0,  10, 1,  1, 0.5,
		// col 2
		0, 0,  0, 0,  0.001, 0,  5, -1,
		// col 3
		0, 0,  0, 0,  0, 0,  20, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'lower', n, A, 1, n, 0, IPIV, 1, 0 );
	assert.ok( info >= 0 );
});

test( 'zhetf2: upper 6x6 with 2x2 pivots (exercises column update k>1)', function t() {
	// Upper 6x6 Hermitian with small diagonal at positions 4,5 to force
	// 2x2 pivot at k=5 (first iteration), then another pattern at lower k.
	// This exercises the upper 2x2 column update loop (lines 241-322).

	const n = 6;

	// Upper Hermitian 6x6: small diag at (4,4) and (5,5) area
	const A = new Complex128Array([
		// col 0
		10, 0,  0, 0,  0, 0,  0, 0,  0, 0,  0, 0,
		// col 1
		0.5, 0.5,  10, 0,  0, 0,  0, 0,  0, 0,  0, 0,
		// col 2
		0.3, -0.3,  0.4, 0.4,  10, 0,  0, 0,  0, 0,  0, 0,
		// col 3
		0.2, 0.1,  0.1, -0.2,  0.5, 0,  10, 0,  0, 0,  0, 0,
		// col 4
		1, 1,  2, -1,  3, 0.5,  1.5, -0.5,  0.01, 0,  0, 0,
		// col 5
		2, -1,  1, 1,  0.5, 0.5,  2, 0,  5, 1,  0.02, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.ok( info >= 0, 'info should be non-negative' );
});

test( 'zhetf2: upper 6x6 with 2x2 pivot kp==kk (no interchange)', function t() {
	// Upper 6x6 where the 2x2 pivot has kp==kk (no interchange needed)
	// This exercises lines 225-228 (kp==kk, kstep==2)
	// Need: small A(k,k) and A(k-1,k-1) both, large A(k-1,k),
	// and imax == k-1 (so kp = k-1 = kk when kstep=2)

	const n = 4;

	// Upper: A(3,3)=0.01, A(2,2)=0.01, A(2,3)=big
	// imax for col 3 will be row with largest off-diag -> likely row 2
	// Then if |A(imax,imax)| < ALPHA*rowmax, kstep=2 and kp=imax=2=k-1=kk
	const A = new Complex128Array([
		// col 0
		10, 0,  0, 0,  0, 0,  0, 0,
		// col 1
		0.1, 0.1,  10, 0,  0, 0,  0, 0,
		// col 2
		0.1, -0.1,  0.1, 0.1,  0.01, 0,  0, 0,
		// col 3
		0.1, 0,  0.1, 0,  5, 1,  0.01, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.ok( info >= 0, 'info should be non-negative' );
});

test( 'zhetf2: upper absakk >= ALPHA*colmax*(colmax/rowmax) path', function t() {
	// Force the path at line 157-159: absakk >= ALPHA*colmax*(colmax/rowmax)
	// Need: absakk < ALPHA*colmax (so we enter the else at 144)
	// but absakk >= ALPHA*colmax*(colmax/rowmax) (rowmax >> colmax)

	const n = 4;

	// A(3,3) is moderate, off-diag in col 3 has one moderate entry,
	// but the row scan of imax finds a very large entry making rowmax huge
	const A = new Complex128Array([
		// col 0
		1, 0,  0, 0,  0, 0,  0, 0,
		// col 1
		0.1, 0,  100, 0,  0, 0,  0, 0,
		// col 2
		0.1, 0,  50, 1,  1, 0,  0, 0,
		// col 3
		0.1, 0,  2, 1,  0.1, 0,  2, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.ok( info >= 0 );
});

test( 'zhetf2: with offsetA > 0', function t() {
	// Test using offset to embed matrix within larger array

	const n = 2;

	// Embed 2x2 matrix at offset 2 in a larger array (LDA=3, but we use offset)
	const A = new Complex128Array([
		99, 99, 99, 99,  // padding at start (2 complex elements)
		5, 0,  0, 0,     // col 0 of embedded matrix
		1, 1,  3, 0      // col 1 of embedded matrix
	]);
	const IPIV = new Int32Array( 2 );

	const info = zhetf2( 'upper', n, A, 1, n, 2, IPIV, 1, 0 );

	assert.equal( info, 0 );
});

test( 'zhetf2: upper 2x2 pivot found when the row maximum lies in column k (A = [[0,1],[1,0]])', function t() {
	// The upper path searched row IMAX over K-IMAX-1 entries instead of
	// K-IMAX, so it never saw A(IMAX,K): for this matrix ROWMAX was the zero
	// diagonal, a 1x1 pivot on 0 was chosen, and the factor was NaN.
	const A = new Complex128Array( [ 0, 0, 1, 0, 1, 0, 0, 0 ] );
	const IPIV = new Int32Array( 2 );
	const info = zhetf2( 'upper', 2, A, 1, 2, 0, IPIV, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( IPIV ), [ -1, -1 ], 'one 2x2 pivot' );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), [ 0, 0, 1, 0, 1, 0, 0, 0 ], 'D is A itself' );
});


// Scale equivariance (ticket 0142) //

/**
* Builds a 4-by-4 Hermitian matrix, scaled by `s`, whose factorization takes two 2-by-2 pivots; only the `uplo` triangle is set.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {number} s - scale factor
* @returns {Complex128Array} matrix
*/
function scaledIndefinite( uplo, s ) {
	// Upper-triangle entries [ i, j, re, im ] (i <= j); every value and its product with a power of two is exact:
	const entries = [
		[ 0, 0, 0, 0 ], [ 1, 1, 0.25, 0 ], [ 2, 2, 0, 0 ], [ 3, 3, 0.5, 0 ],
		[ 0, 1, 3, 2 ], [ 0, 2, 1, -1 ], [ 0, 3, 2, 0.5 ],
		[ 1, 2, 1, 1.5 ], [ 1, 3, -0.5, 2 ], [ 2, 3, 4, -3 ]
	];
	const A = new Complex128Array( 16 );
	const Av = reinterpret( A, 0 );
	let idx;
	let k;
	for ( k = 0; k < entries.length; k++ ) {
		if ( uplo === 'upper' ) {
			idx = 2 * ( ( entries[ k ][ 1 ] * 4 ) + entries[ k ][ 0 ] );
			Av[ idx + 1 ] = entries[ k ][ 3 ] * s;
		} else {
			idx = 2 * ( ( entries[ k ][ 0 ] * 4 ) + entries[ k ][ 1 ] );
			Av[ idx + 1 ] = -entries[ k ][ 3 ] * s;
		}
		Av[ idx ] = entries[ k ][ 2 ] * s;
	}
	return A;
}

/**
* Marks the column-major positions of a factored 4-by-4 matrix that hold entries of the block-diagonal factor D (as opposed to multipliers).
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {Int32Array} IPIV - pivot indices (negative entries mark 2-by-2 blocks)
* @returns {Array<boolean>} mask
*/
function blockDiagonalMask( uplo, IPIV ) {
	const mask = [];
	let k;
	for ( k = 0; k < 16; k++ ) {
		mask.push( false );
	}
	if ( uplo === 'upper' ) {
		k = 3;
		while ( k >= 0 ) {
			mask[ ( k * 4 ) + k ] = true;
			if ( IPIV[ k ] < 0 ) {
				mask[ ( ( k - 1 ) * 4 ) + k - 1 ] = true;
				mask[ ( k * 4 ) + k - 1 ] = true;
				k -= 2;
			} else {
				k -= 1;
			}
		}
	} else {
		k = 0;
		while ( k < 4 ) {
			mask[ ( k * 4 ) + k ] = true;
			if ( IPIV[ k ] < 0 ) {
				mask[ ( ( k + 1 ) * 4 ) + k + 1 ] = true;
				mask[ ( k * 4 ) + k + 1 ] = true;
				k += 2;
			} else {
				k += 1;
			}
		}
	}
	return mask;
}

test( 'zhetf2: a matrix scaled by 2^-600 and 2^600 factors to the unscaled factors times the scale, with the same pivots (ticket 0142)', function t() {
	// The 2-by-2 pivot update divides by D = DLAPY2( A(k-1,k) ). Computed as sqrt( re*re + im*im ), D was 0 at scale 2^-600 (squares underflow) and Infinity at 2^600 (squares overflow). With a scaled modulus, scaling A by a power of two scales D exactly, leaves the multipliers unchanged, and yields the same pivots. No product of two scaled entries is formed, so equality is exact.
	const uplos = [ 'upper', 'lower' ];
	const scales = [ Math.pow( 2, -600 ), Math.pow( 2, 600 ) ];
	let refIPIV;
	let refInfo;
	let IPIV;
	let info;
	let mask;
	let refA;
	let si;
	let ui;
	let Av;
	let A;
	let s;
	let i;
	for ( ui = 0; ui < uplos.length; ui++ ) {
		A = scaledIndefinite( uplos[ ui ], 1.0 );
		refIPIV = new Int32Array( 4 );
		refInfo = zhetf2( uplos[ ui ], 4, A, 1, 4, 0, refIPIV, 1, 0 );
		refA = reinterpret( A, 0 );
		assert.strictEqual( refInfo, 0, uplos[ ui ] + ': info' );
		assert.ok( refIPIV[ 0 ] < 0 && refIPIV[ 3 ] < 0, uplos[ ui ] + ': two 2-by-2 pivots' );
		mask = blockDiagonalMask( uplos[ ui ], refIPIV );
		for ( si = 0; si < scales.length; si++ ) {
			s = scales[ si ];
			A = scaledIndefinite( uplos[ ui ], s );
			IPIV = new Int32Array( 4 );
			info = zhetf2( uplos[ ui ], 4, A, 1, 4, 0, IPIV, 1, 0 );
			Av = reinterpret( A, 0 );
			assert.strictEqual( info, refInfo, uplos[ ui ] + ', s=' + s + ': info' );
			assert.deepStrictEqual( Array.from( IPIV ), Array.from( refIPIV ), uplos[ ui ] + ', s=' + s + ': IPIV' );
			for ( i = 0; i < 32; i++ ) {
				assert.strictEqual( Av[ i ], ( mask[ i >> 1 ] ) ? refA[ i ] * s : refA[ i ], uplos[ ui ] + ', s=' + s + ': A[' + i + ']' );
			}
		}
	}
});

test( 'zhetf2: upper_5x5_2x2 (2x2 pivot at k > 1 with complex D12; bit-exact against the reference)', function t() {
	const tc = upper_5x5_2x2;
	const n = 5;

	// Column-major upper Hermitian 5x5; the strictly lower part is zero.
	const A = new Complex128Array([
		// col 0
		9, 0,  0, 0,  0, 0,  0, 0,  0, 0,
		// col 1
		1, 0.5,  8, 0,  0, 0,  0, 0,  0, 0,
		// col 2
		0.5, -1,  2, 1,  7, 0,  0, 0,  0, 0,
		// col 3
		3, 1,  1, -2,  0.5, 0.5,  0.4, 0,  0, 0,
		// col 4
		0.5, 2,  1, 1,  2, -1,  10, -5,  0.7, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.equal( info, tc.info );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ) );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), extractSubmatrix( tc.A, n, 6 ), 'A' );
});

test( 'zhetf2: 2x2 pivot (upper): D is DLAPY2 of the off-diagonal A(k-1,k), not its modulus; bit-exact against the reference (ticket 0150)', function t() {
	const tc = dlapy2_upper_3x3;
	const n = 3;

	// D = DLAPY2( 1, -1.5 ) differs in the last bit from |1 - 1.5i|.
	const A = new Complex128Array( [
		// col 0
		9, 0,  0, 0,  0, 0,
		// col 1
		1, 0.5,  0.1, 0,  0, 0,
		// col 2
		0.5, -1,  1, -1.5,  0.2, 0
	] );
	const IPIV = new Int32Array( n );
	let expected;
	let Av;
	let i;

	const info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.strictEqual( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ), 'IPIV' );
	Av = reinterpret( A, 0 );
	expected = extractSubmatrix( tc.A, n, 6 );
	for ( i = 0; i < 2 * n * n; i++ ) {
		assert.ok( Object.is( Av[ i ], expected[ i ] ), 'A[' + i + ']: expected ' + expected[ i ] + ', got ' + Av[ i ] );
	}
});

test( 'zhetf2: 2x2 pivot (lower): D is DLAPY2 of the off-diagonal A(k+1,k), not its modulus; bit-exact against the reference (ticket 0150)', function t() {
	const tc = dlapy2_lower_3x3;
	const n = 3;

	// D = DLAPY2( 1, -1.5 ) differs in the last bit from |1 - 1.5i|.
	const A = new Complex128Array( [
		// col 0
		0.1, 0,  1, -1.5,  1, 0.5,
		// col 1
		0, 0,  0.2, 0,  0.5, -1,
		// col 2
		0, 0,  0, 0,  9, 0
	] );
	const IPIV = new Int32Array( n );
	let expected;
	let Av;
	let i;

	const info = zhetf2( 'lower', n, A, 1, n, 0, IPIV, 1, 0 );

	assert.strictEqual( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ), 'IPIV' );
	Av = reinterpret( A, 0 );
	expected = extractSubmatrix( tc.A, n, 6 );
	for ( i = 0; i < 2 * n * n; i++ ) {
		assert.ok( Object.is( Av[ i ], expected[ i ] ), 'A[' + i + ']: expected ' + expected[ i ] + ', got ' + Av[ i ] );
	}
});


// SIGNED ZEROS (ticket 0152) //

// Inputs of the signed-zero cases in test/fortran/test_zhetf2.f90: the upper triangle by columns, as ( re, im ) pairs.
const SZ_UPPER = [ -0.3, 0.0, -3.0, -0.0, 2.0, 0.0, 1.5, 0.0, -0.5, -0.0, -0.05, 0.0, -2.0, 0.0, -1.0, -0.0, 4.0, -0.0, -0.1, 0.0 ];
const SZ_LOWER = [ -0.1, 0.0, 4.0, -0.0, -0.05, 0.0, -1.0, -0.0, -0.5, -0.0, 2.0, 0.0, -2.0, 0.0, 1.5, 0.0, -3.0, -0.0, -0.3, 0.0 ];

/**
* Returns the column-major Hermitian matrix whose upper triangle, by columns, is `upper`; the lower triangle is its conjugate.
*
* @private
* @param {NonNegativeInteger} N - order
* @param {Array} upper - upper triangle as ( re, im ) pairs
* @returns {Float64Array} interleaved matrix
*/
function hermitian( N, upper ) {
	let out;
	let p;
	let i;
	let j;
	out = new Float64Array( 2 * N * N );
	p = 0;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			out[ 2 * ( i + ( j * N ) ) ] = upper[ p ];
			out[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = upper[ p + 1 ];
			if ( i < j ) {
				out[ 2 * ( j + ( i * N ) ) ] = upper[ p ];
				out[ ( 2 * ( j + ( i * N ) ) ) + 1 ] = -upper[ p + 1 ];
			}
			p += 2;
		}
	}
	return out;
}

test( 'zhetf2: matches the reference on signed zeros with 2-by-2 pivots (upper), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let A;
	A = new Complex128Array( hermitian( 4, SZ_UPPER ) );
	IPIV = new Int32Array( 4 );
	info = zhetf2( 'upper', 4, A, 1, 4, 0, IPIV, 1, 0 );
	assert.equal( info, zhetf2_signed_zeros_upper.info, 'info' );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( zhetf2_signed_zeros_upper.ipiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zhetf2_signed_zeros_upper.a, 'a' );
});

test( 'zhetf2: matches the reference on signed zeros with 2-by-2 pivots (lower), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let A;
	A = new Complex128Array( hermitian( 4, SZ_LOWER ) );
	IPIV = new Int32Array( 4 );
	info = zhetf2( 'lower', 4, A, 1, 4, 0, IPIV, 1, 0 );
	assert.equal( info, zhetf2_signed_zeros_lower.info, 'info' );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( zhetf2_signed_zeros_lower.ipiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zhetf2_signed_zeros_lower.a, 'a' );
});

test( 'zhetf2: offcol_rowmax_upper (the off-column part of ROWMAX selects a 2x2 pivot)', function t() {
	const tc = offcol_rowmax_upper;
	const n = 4;
	const A = new Complex128Array( [ 2, 0, 0, 0, 0, 0, 0, 0, 0.5, 0.1, 3, 0, 0, 0, 0, 0, 0.2, 0.1, 10, 1, 1, 0, 0, 0, 0.3, 0, 0.4, 0.1, 1, 0.5, 0.01, 0 ] ); // eslint-disable-line max-len
	const IPIV = new Int32Array( n );
	const info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( Array.from( reinterpret( A, 0 ) ), extractSubmatrix( tc.A, n, 6 ), 1e-13, 'A' );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ) );
});

test( 'zhetf2: offcol_rowmax_lower (the off-column part of ROWMAX selects a 2x2 pivot)', function t() {
	const tc = offcol_rowmax_lower;
	const n = 4;
	const A = new Complex128Array( [ 0.01, 0, 1, 0.5, 0.4, 0.1, 0.3, 0, 0, 0, 1, 0, 10, 1, 0.2, 0.1, 0, 0, 0, 0, 3, 0, 0.5, 0.1, 0, 0, 0, 0, 0, 0, 2, 0 ] ); // eslint-disable-line max-len
	const IPIV = new Int32Array( n );
	const info = zhetf2( 'lower', n, A, 1, n, 0, IPIV, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( Array.from( reinterpret( A, 0 ) ), extractSubmatrix( tc.A, n, 6 ), 1e-13, 'A' );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ) );
});

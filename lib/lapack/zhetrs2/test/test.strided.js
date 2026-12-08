// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import { EXACT } from '../../../../test/harness/exact.js';
import zhetf2 from '../../zhetf2/lib/base.js';
import zhetrs2 from './../lib/strided.js';

// FIXTURES //

import upper_4x4_1rhs from './fixtures/upper_4x4_1rhs.json' with { type: 'json' };
import lower_4x4_2rhs from './fixtures/lower_4x4_2rhs.json' with { type: 'json' };
import upper_6x6_2x2 from './fixtures/upper_6x6_2x2.json' with { type: 'json' };
import lower_6x6_2x2 from './fixtures/lower_6x6_2x2.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

// TESTS //

test( 'zhetrs2: N=0 quick return', function t() {

	const A = new Complex128Array( 0 );
	const B = new Complex128Array( 0 );
	const IPIV = new Int32Array( 0 );
	const WORK = new Complex128Array( 0 );

	const info = zhetrs2( 'upper', 0, 1, A, 1, 1, 0, IPIV, 1, 0, B, 1, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0 );
});

test( 'zhetrs2: NRHS=0 quick return', function t() {

	const A = new Complex128Array( 4 );
	const B = new Complex128Array( 0 );
	const IPIV = new Int32Array( 2 );
	const WORK = new Complex128Array( 2 );

	const info = zhetrs2( 'upper', 2, 0, A, 1, 2, 0, IPIV, 1, 0, B, 1, 0, 0, WORK, 1, 0 );
	assert.equal( info, 0 );
});

test( 'zhetrs2: upper_4x4_1rhs (fixture)', function t() {
	let info;

	const tc = upper_4x4_1rhs;
	const n = 4;

	const A = new Complex128Array([
		4, 0,    0, 0,    0, 0,    0, 0,
		1, 2,    5, 0,    0, 0,    0, 0,
		3, -1,   2, 1,    7, 0,    0, 0,
		0.5, 0.5, 1, -2,  3, 0,    6, 0
	]);
	const IPIV = new Int32Array( n );

	info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );
	assert.equal( info, 0 );

	const B = new Complex128Array([ 1, 0,  2, 1,  -1, 3,  0.5, -0.5 ]);
	const WORK = new Complex128Array( n );

	info = zhetrs2( 'upper', n, 1, A, 1, n, 0, IPIV, 1, 0, B, 1, n, 0, WORK, 1, 0 );

	assert.equal( info, 0 );
	const Bv = reinterpret( B, 0 );
	assertArrayClose( Array.from( Bv ), tc.B, 1e-12, 'B' );
});

test( 'zhetrs2: lower_4x4_2rhs (fixture)', function t() {
	let info;

	const tc = lower_4x4_2rhs;
	const n = 4;
	const nrhs = 2;

	const A = new Complex128Array([
		4, 0,    1, -2,   3, 1,    0.5, -0.5,
		0, 0,    5, 0,    2, -1,   1, 2,
		0, 0,    0, 0,    7, 0,    3, 0,
		0, 0,    0, 0,    0, 0,    6, 0
	]);
	const IPIV = new Int32Array( n );

	info = zhetf2( 'lower', n, A, 1, n, 0, IPIV, 1, 0 );
	assert.equal( info, 0 );

	const B = new Complex128Array([
		1, 0,  2, 1,  -1, 3,  0.5, -0.5,
		0, 1,  1, 0,  2, -1,  -1, 2
	]);
	const WORK = new Complex128Array( n );

	info = zhetrs2( 'lower', n, nrhs, A, 1, n, 0, IPIV, 1, 0, B, 1, n, 0, WORK, 1, 0 );

	assert.equal( info, 0 );
	const Bv = reinterpret( B, 0 );

	const expected = tc.B.slice( 0, 2 * n * nrhs );
	assertArrayClose( Array.from( Bv ), expected, 1e-12, 'B' );
});

test( 'zhetrs2: upper n=1', function t() {
	let info;

	const A = new Complex128Array([ 5, 0 ]);
	const IPIV = new Int32Array([ 0 ]);

	info = zhetf2( 'upper', 1, A, 1, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0 );

	const B = new Complex128Array([ 10, 5 ]);
	const WORK = new Complex128Array( 1 );

	info = zhetrs2( 'upper', 1, 1, A, 1, 1, 0, IPIV, 1, 0, B, 1, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0 );

	const Bv = reinterpret( B, 0 );
	assertClose( Bv[ 0 ], 2.0, 1e-14, 'B real' );
	assertClose( Bv[ 1 ], 1.0, 1e-14, 'B imag' );
});

test( 'zhetrs2: lower n=1', function t() {
	let info;

	const A = new Complex128Array([ 4, 0 ]);
	const IPIV = new Int32Array([ 0 ]);

	info = zhetf2( 'lower', 1, A, 1, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0 );

	const B = new Complex128Array([ 8, 4 ]);
	const WORK = new Complex128Array( 1 );

	info = zhetrs2( 'lower', 1, 1, A, 1, 1, 0, IPIV, 1, 0, B, 1, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0 );

	const Bv = reinterpret( B, 0 );
	assertClose( Bv[ 0 ], 2.0, 1e-14, 'B real' );
	assertClose( Bv[ 1 ], 1.0, 1e-14, 'B imag' );
});

test( 'zhetrs2: upper 4x4 with interchange (kp != k)', function t() {
	let info, i;

	const n = 4;

	const A = new Complex128Array([
		4, 0,    0, 0,    0, 0,    0, 0,
		0.5, 0.5, 5, 0,   0, 0,    0, 0,
		0.3, -0.3, 0.4, 0.4, 7, 0, 0, 0,
		3, 1,    0.5, -0.5, 1, 0,  6, 0
	]);
	const IPIV = new Int32Array( n );

	info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );
	assert.equal( info, 0 );

	const B = new Complex128Array([ 1, 0, 2, 1, -1, 3, 0.5, -0.5 ]);
	const WORK = new Complex128Array( n );

	info = zhetrs2( 'upper', n, 1, A, 1, n, 0, IPIV, 1, 0, B, 1, n, 0, WORK, 1, 0 );
	assert.equal( info, 0 );

	const Bv = reinterpret( B, 0 );
	for ( i = 0; i < Bv.length; i++ ) {
		assert.ok( isFinite( Bv[ i ] ), 'B[' + i + '] should be finite' );
	}
});

test( 'zhetrs2: lower 4x4 with interchange and 3 RHS', function t() {
	let info, i;

	const n = 4;
	const nrhs = 3;

	const A = new Complex128Array([
		4, 0,    1, -2,   3, 1,    0.5, -0.5,
		0, 0,    5, 0,    2, -1,   1, 2,
		0, 0,    0, 0,    7, 0,    3, 0,
		0, 0,    0, 0,    0, 0,    6, 0
	]);
	const IPIV = new Int32Array( n );

	info = zhetf2( 'lower', n, A, 1, n, 0, IPIV, 1, 0 );
	assert.equal( info, 0 );

	const B = new Complex128Array([
		1, 0,  2, 1,  -1, 3,  0.5, -0.5,
		0, 1,  1, 0,  2, -1,  -1, 2,
		3, -1,  0, 0.5,  1, 1,  -2, 0
	]);
	const WORK = new Complex128Array( n );

	info = zhetrs2( 'lower', n, nrhs, A, 1, n, 0, IPIV, 1, 0, B, 1, n, 0, WORK, 1, 0 );
	assert.equal( info, 0 );

	const Bv = reinterpret( B, 0 );
	for ( i = 0; i < Bv.length; i++ ) {
		assert.ok( isFinite( Bv[ i ] ), 'B[' + i + '] should be finite' );
	}
});

test( 'zhetrs2: upper with 2x2 pivots', function t() {
	let info, i;

	const n = 6;

	// Upper Hermitian with small diagonal to force 2x2 pivots
	const A = new Complex128Array([
		10, 0,  0, 0,  0, 0,  0, 0,  0, 0,  0, 0,
		0.5, 0.5,  10, 0,  0, 0,  0, 0,  0, 0,  0, 0,
		0.3, -0.3,  0.4, 0.4,  10, 0,  0, 0,  0, 0,  0, 0,
		0.2, 0.1,  0.1, -0.2,  0.5, 0,  10, 0,  0, 0,  0, 0,
		1, 1,  2, -1,  3, 0.5,  1.5, -0.5,  0.01, 0,  0, 0,
		2, -1,  1, 1,  0.5, 0.5,  2, 0,  5, 1,  0.02, 0
	]);
	const IPIV = new Int32Array( n );

	info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );
	assert.equal( info, 0 );

	const B = new Complex128Array([ 1, 0,  2, -1,  0.5, 0.5,  -1, 3,  2, 0,  1, -1 ]);
	const WORK = new Complex128Array( n );

	info = zhetrs2( 'upper', n, 1, A, 1, n, 0, IPIV, 1, 0, B, 1, n, 0, WORK, 1, 0 );
	assert.equal( info, 0 );

	const Bv = reinterpret( B, 0 );
	for ( i = 0; i < Bv.length; i++ ) {
		assert.ok( isFinite( Bv[ i ] ), 'B[' + i + '] should be finite' );
	}
});

test( 'zhetrs2: lower with 2x2 pivots', function t() {
	let info, i;

	const n = 6;

	const A = new Complex128Array([
		0.01, 0,  5, -1,  1, 1,  0.5, -0.5,  2, 0,  1, -1,
		0, 0,  0.02, 0,  2, -1,  1, 1,  1.5, -0.5,  0, -3,
		0, 0,  0, 0,  8, 0,  3, 0,  0, 2,  1, 0,
		0, 0,  0, 0,  0, 0,  7, 0,  1, 0.5,  2, -2,
		0, 0,  0, 0,  0, 0,  0, 0,  6, 0,  0.5, 1,
		0, 0,  0, 0,  0, 0,  0, 0,  0, 0,  5, 0
	]);
	const IPIV = new Int32Array( n );

	info = zhetf2( 'lower', n, A, 1, n, 0, IPIV, 1, 0 );
	assert.equal( info, 0 );

	const B = new Complex128Array([ 1, 0,  2, -1,  0.5, 0.5,  -1, 3,  2, 0,  1, -1 ]);
	const WORK = new Complex128Array( n );

	info = zhetrs2( 'lower', n, 1, A, 1, n, 0, IPIV, 1, 0, B, 1, n, 0, WORK, 1, 0 );
	assert.equal( info, 0 );

	const Bv = reinterpret( B, 0 );
	for ( i = 0; i < Bv.length; i++ ) {
		assert.ok( isFinite( Bv[ i ] ), 'B[' + i + '] should be finite' );
	}
});

test( 'zhetrs2: lower with 2x2 pivots and multiple RHS', function t() {
	let info, i;

	const n = 6;
	const nrhs = 3;

	const A = new Complex128Array([
		0.01, 0,  5, -1,  1, 1,  0.5, -0.5,  2, 0,  1, -1,
		0, 0,  0.02, 0,  2, -1,  1, 1,  1.5, -0.5,  0, -3,
		0, 0,  0, 0,  8, 0,  3, 0,  0, 2,  1, 0,
		0, 0,  0, 0,  0, 0,  7, 0,  1, 0.5,  2, -2,
		0, 0,  0, 0,  0, 0,  0, 0,  6, 0,  0.5, 1,
		0, 0,  0, 0,  0, 0,  0, 0,  0, 0,  5, 0
	]);
	const IPIV = new Int32Array( n );

	info = zhetf2( 'lower', n, A, 1, n, 0, IPIV, 1, 0 );
	assert.equal( info, 0 );

	const B = new Complex128Array([
		1, 0,  2, -1,  0.5, 0.5,  -1, 3,  2, 0,  1, -1,
		0, 1,  1, 0,  2, -1,  -1, 2,  0.5, 0.5,  3, 0,
		2, 1,  -1, 0.5,  0, 3,  1, -2,  -0.5, 1,  2, 2
	]);
	const WORK = new Complex128Array( n );

	info = zhetrs2( 'lower', n, nrhs, A, 1, n, 0, IPIV, 1, 0, B, 1, n, 0, WORK, 1, 0 );
	assert.equal( info, 0 );

	const Bv = reinterpret( B, 0 );
	for ( i = 0; i < Bv.length; i++ ) {
		assert.ok( isFinite( Bv[ i ] ), 'B[' + i + '] should be finite' );
	}
});

test( 'zhetrs2: upper 3x3 diag dominant', function t() {
	let info, i;

	const n = 3;

	const A = new Complex128Array([
		10, 0,   0, 0,    0, 0,
		1, 1,    10, 0,   0, 0,
		0.5, -0.5, 1, 0,  10, 0
	]);
	const IPIV = new Int32Array( n );

	info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );
	assert.equal( info, 0 );

	const B = new Complex128Array([ 5, 0, 3, 1, 2, -1 ]);
	const WORK = new Complex128Array( n );

	info = zhetrs2( 'upper', n, 1, A, 1, n, 0, IPIV, 1, 0, B, 1, n, 0, WORK, 1, 0 );
	assert.equal( info, 0 );

	const Bv = reinterpret( B, 0 );
	for ( i = 0; i < Bv.length; i++ ) {
		assert.ok( isFinite( Bv[ i ] ), 'B[' + i + '] should be finite' );
	}
});

test( 'zhetrs2: lower 3x3 diag dominant', function t() {
	let info, i;

	const n = 3;

	const A = new Complex128Array([
		10, 0,   1, -1,   0.5, 0.5,
		0, 0,    10, 0,   1, 0,
		0, 0,    0, 0,    10, 0
	]);
	const IPIV = new Int32Array( n );

	info = zhetf2( 'lower', n, A, 1, n, 0, IPIV, 1, 0 );
	assert.equal( info, 0 );

	const B = new Complex128Array([ 5, 0, 3, 1, 2, -1 ]);
	const WORK = new Complex128Array( n );

	info = zhetrs2( 'lower', n, 1, A, 1, n, 0, IPIV, 1, 0, B, 1, n, 0, WORK, 1, 0 );
	assert.equal( info, 0 );

	const Bv = reinterpret( B, 0 );
	for ( i = 0; i < Bv.length; i++ ) {
		assert.ok( isFinite( Bv[ i ] ), 'B[' + i + '] should be finite' );
	}
});

test( 'zhetrs2: upper 4x4 with 2 RHS', function t() {
	let info, i;

	const n = 4;
	const nrhs = 2;

	const A = new Complex128Array([
		4, 0,    0, 0,    0, 0,    0, 0,
		1, 2,    5, 0,    0, 0,    0, 0,
		3, -1,   2, 1,    7, 0,    0, 0,
		0.5, 0.5, 1, -2,  3, 0,    6, 0
	]);
	const IPIV = new Int32Array( n );

	info = zhetf2( 'upper', n, A, 1, n, 0, IPIV, 1, 0 );
	assert.equal( info, 0 );

	const B = new Complex128Array([
		1, 0,  2, 1,  -1, 3,  0.5, -0.5,
		0, 1,  1, 0,  2, -1,  -1, 2
	]);
	const WORK = new Complex128Array( n );

	info = zhetrs2( 'upper', n, nrhs, A, 1, n, 0, IPIV, 1, 0, B, 1, n, 0, WORK, 1, 0 );
	assert.equal( info, 0 );

	const Bv = reinterpret( B, 0 );
	for ( i = 0; i < Bv.length; i++ ) {
		assert.ok( isFinite( Bv[ i ] ), 'B[' + i + '] should be finite' );
	}
});

/**
* Solves with the reference's factorization of a fixture case and compares B with the reference.
*
* ## Notes
*
* -   With `uplo = 'upper'` B matches the reference bit for bit. With `uplo = 'lower'` ZHETRS2 solves with ZTRSM's (left, lower, conjugate-transpose) branch, which keeps its tiled summation order in the default mode (ticket 0133), so B can differ from the reference in the last bit there; the default mode compares it to a relative 1e-14, the reference-exact mode bit for bit.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {Object} tc - fixture case (`a_factored` with leading dimension 6, Fortran `ipiv`, solution `B`); the reference program fills the triangle ZHETRS2 does not read with junk and gives the 2x2 block's diagonal entries imaginary parts
*/
function runFactoredFixture( uplo, tc ) {
	const n = 6;
	const A = new Complex128Array( new Float64Array( tc.a_factored ).buffer );
	const IPIV = new Int32Array( n );
	const B = new Complex128Array([ 1, 0,  2, -1,  0.5, 0.5,  -1, 3,  2, 0,  1, -1 ]);
	const WORK = new Complex128Array( n );
	let i;
	for ( i = 0; i < n; i++ ) {
		IPIV[ i ] = ( tc.ipiv[ i ] > 0 ) ? tc.ipiv[ i ] - 1 : tc.ipiv[ i ];
	}
	const info = zhetrs2( uplo, n, 1, A, 1, n, 0, IPIV, 1, 0, B, 1, n, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	if ( uplo === 'upper' || EXACT ) {
		assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
	} else {
		assertArrayClose( Array.from( reinterpret( B, 0 ) ), tc.B, 1e-14, 'B' );
	}
}

test( 'zhetrs2: upper_6x6_2x2 (2x2 pivot with distinct D diagonal, reference factorization)', function t() {
	runFactoredFixture( 'upper', upper_6x6_2x2 );
});

test( 'zhetrs2: lower_6x6_2x2 (2x2 pivot with distinct D diagonal, reference factorization)', function t() {
	runFactoredFixture( 'lower', lower_6x6_2x2 );
});

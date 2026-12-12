/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, camelcase, max-len */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zla_geamv from './../lib/zla_geamv.js';


// TESTS //

test( 'zla_geamv is a function', function t() {
	assert.strictEqual( typeof zla_geamv, 'function', 'is a function' );
});

test( 'zla_geamv has expected arity', function t() {
	assert.strictEqual( zla_geamv.length, 12, 'has expected arity' );
});

test( 'zla_geamv throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		zla_geamv( 'bogus', 'no-transpose', 2, 2, 1.0, new Complex128Array( 4 ), 2, new Complex128Array( 2 ), 1, 0.0, new Float64Array( 2 ), 1 );
	}, /invalid argument/ );
});

test( 'zla_geamv throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		zla_geamv( 'row-major', 'bogus', 2, 2, 1.0, new Complex128Array( 4 ), 2, new Complex128Array( 2 ), 1, 0.0, new Float64Array( 2 ), 1 );
	}, /invalid argument/ );
});

test( 'zla_geamv throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		zla_geamv( 'row-major', 'no-transpose', -1, 2, 1.0, new Complex128Array( 4 ), 2, new Complex128Array( 2 ), 1, 0.0, new Float64Array( 2 ), 1 );
	}, /invalid argument/ );
});

test( 'zla_geamv throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zla_geamv( 'row-major', 'no-transpose', 2, -1, 1.0, new Complex128Array( 4 ), 2, new Complex128Array( 2 ), 1, 0.0, new Float64Array( 2 ), 1 );
	}, /invalid argument/ );
});

test( 'zla_geamv throws RangeError for invalid LDA (row-major)', function t() {
	assert.throws( function throws() {
		zla_geamv( 'row-major', 'no-transpose', 3, 3, 1.0, new Complex128Array( 9 ), 1, new Complex128Array( 3 ), 1, 0.0, new Float64Array( 3 ), 1 );
	}, /invalid argument/ );
});

test( 'zla_geamv throws RangeError for invalid LDA (column-major)', function t() {
	assert.throws( function throws() {
		zla_geamv( 'column-major', 'no-transpose', 3, 3, 1.0, new Complex128Array( 9 ), 1, new Complex128Array( 3 ), 1, 0.0, new Float64Array( 3 ), 1 );
	}, /invalid argument/ );
});

test( 'zla_geamv computes column-major no-transpose result (real inputs)', function t() {
	// A (column-major, LDA=3), all real entries; CABS1 reduces to abs.
	//   [ 1 -2  3 ]
	//   [-4  5 -6 ]
	//   [ 7 -8  9 ]
	const A = new Complex128Array([
		1.0,
		0.0,
		-4.0,
		0.0,
		7.0,
		0.0,
		-2.0,
		0.0,
		5.0,
		0.0,
		-8.0,
		0.0,
		3.0,
		0.0,
		-6.0,
		0.0,
		9.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		-2.0,
		0.0,
		3.0,
		0.0
	]);
	const y = new Float64Array([
		0.0,
		0.0,
		0.0
	]);
	zla_geamv( 'column-major', 'no-transpose', 3, 3, 1.0, A, 3, x, 1, 0.0, y, 1 );

	// Expected: |A|*|x| = [14, 32, 50]
	assert.ok( Math.abs( y[ 0 ] - 14.0 ) < 1e-14 );
	assert.ok( Math.abs( y[ 1 ] - 32.0 ) < 1e-14 );
	assert.ok( Math.abs( y[ 2 ] - 50.0 ) < 1e-14 );
});

test( 'zla_geamv computes row-major transpose with complex inputs', function t() {
	// A row-major, 2x2: row 0 = [(1,1),(2,-1)], row 1 = [(0,3),(4,0)]
	const A = new Complex128Array([
		1.0,
		1.0,
		2.0,
		-1.0,
		0.0,
		3.0,
		4.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		0.0,
		1.0
	]);
	const y = new Float64Array([
		0.0,
		0.0
	]);
	zla_geamv( 'row-major', 'transpose', 2, 2, 1.0, A, 2, x, 1, 0.0, y, 1 );

	// |A^T| = [[2, 3], [3, 4]] applied to |x| = [1, 1]

	// y[0] = 2 + 3 = 5; y[1] = 3 + 4 = 7
	assert.ok( Math.abs( y[ 0 ] - 5.0 ) < 1e-12 );
	assert.ok( Math.abs( y[ 1 ] - 7.0 ) < 1e-12 );
});

test( 'zla_geamv quick return (M=0)', function t() {
	const y = new Float64Array([
		5.0,
		6.0
	]);
	zla_geamv( 'column-major', 'no-transpose', 0, 2, 1.0, new Complex128Array( 0 ), 1, new Complex128Array( 2 ), 1, 0.0, y, 1 );
	assert.strictEqual( y[ 0 ], 5.0 );
	assert.strictEqual( y[ 1 ], 6.0 );
});

test( 'zla_geamv: x and y read and written backward at a negative stride give the result of positive stride', function t() {
	// A = [ 1+2i 5+6i; 3+4i 7+8i ] (column-major), x = [ 1+i, 2-i ].
	const A = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0 ] );
	const expected = new Float64Array( 2 );
	const yNeg = new Float64Array( 3 );
	let trans;
	for ( trans of [ 'no-transpose', 'transpose' ] ) {
		expected.fill( 0.0 );
		yNeg.fill( 0.0 );
		zla_geamv( 'column-major', trans, 2, 2, 1.0, A, 2, new Complex128Array( [ 1.0, 1.0, 2.0, -1.0 ] ), 1, 0.0, expected, 1 );

		// Reversed storage: x at stride -1, y at stride -2 (y[2] holds the first element).
		zla_geamv( 'column-major', trans, 2, 2, 1.0, A, 2, new Complex128Array( [ 2.0, -1.0, 1.0, 1.0 ] ), -1, 0.0, yNeg, -2 );
		assert.deepStrictEqual( [ yNeg[ 2 ], yNeg[ 0 ] ], Array.from( expected ), trans );
		assert.strictEqual( yNeg[ 1 ], 0.0, trans + ': y[1] is not an element' );
	}
});

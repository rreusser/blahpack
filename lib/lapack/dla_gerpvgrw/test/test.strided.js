/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dla_gerpvgrw from './../lib/strided.js';
import basic_3x3 from './fixtures/basic_3x3.json' with { type: 'json' };
import ncols_zero from './fixtures/ncols_zero.json' with { type: 'json' };
import one_by_one from './fixtures/one_by_one.json' with { type: 'json' };
import one_by_one_growth from './fixtures/one_by_one_growth.json' with { type: 'json' };
import zero_u_column from './fixtures/zero_u_column.json' with { type: 'json' };
import pivot_growth_2x2 from './fixtures/pivot_growth_2x2.json' with { type: 'json' };
import ratio_less_than_one from './fixtures/ratio_less_than_one.json' with { type: 'json' };
import ncols_less_than_n from './fixtures/ncols_less_than_n.json' with { type: 'json' };
import large_values from './fixtures/large_values.json' with { type: 'json' };


// FUNCTIONS //

function approxEqual( actual, expected, tol, msg ) {
	const abs = Math.abs( actual - expected );
	const ref = ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( abs <= tol * ref, msg + ' got=' + actual + ' expected=' + expected );
}


/**
* Builds a 4x4 column-major matrix (LDA=4) from a list of `[ i, j, value ]` entries (zero-based).
*
* @private
* @param {Array} entries - matrix entries
* @returns {Float64Array} matrix
*/
function mat4( entries ) {
	const out = new Float64Array( 16 );
	let k;
	for ( k = 0; k < entries.length; k++ ) {
		out[ entries[ k ][ 0 ] + ( 4 * entries[ k ][ 1 ] ) ] = entries[ k ][ 2 ];
	}
	return out;
}


// VARIABLES //

const A_BASIC = [ [ 0, 0, 6 ], [ 0, 1, 2 ], [ 0, 2, 1 ], [ 1, 0, 2 ], [ 1, 1, 5 ], [ 1, 2, 3 ], [ 2, 0, 1 ], [ 2, 1, 3 ], [ 2, 2, 4 ] ];
const AF_BASIC = [ [ 0, 0, 6 ], [ 0, 1, 2 ], [ 0, 2, 1 ], [ 1, 1, 4 ], [ 1, 2, 2.5 ], [ 2, 2, 2 ] ];

// Inputs mirror test/fortran/test_dla_gerpvgrw.f90 (LDA = LDAF = 4):
const CASES = [
	{ 'tc': basic_3x3, 'N': 3, 'ncols': 3, 'A': A_BASIC, 'AF': AF_BASIC },
	{ 'tc': ncols_zero, 'N': 3, 'ncols': 0, 'A': A_BASIC, 'AF': AF_BASIC },
	{ 'tc': one_by_one, 'N': 1, 'ncols': 1, 'A': [ [ 0, 0, 5 ] ], 'AF': [ [ 0, 0, 5 ] ] },
	{ 'tc': one_by_one_growth, 'N': 1, 'ncols': 1, 'A': [ [ 0, 0, 3 ] ], 'AF': [ [ 0, 0, 6 ] ] },
	{ 'tc': zero_u_column, 'N': 3, 'ncols': 3, 'A': [ [ 0, 0, 4 ], [ 0, 2, 3 ], [ 1, 0, 2 ], [ 1, 2, 1 ], [ 2, 0, 1 ], [ 2, 2, 2 ] ], 'AF': [ [ 0, 0, 4 ], [ 0, 2, 3 ], [ 1, 2, 1 ], [ 2, 2, 2 ] ] },
	{ 'tc': pivot_growth_2x2, 'N': 2, 'ncols': 2, 'A': [ [ 0, 0, 10 ], [ 0, 1, 8 ], [ 1, 0, 7 ], [ 1, 1, 9 ] ], 'AF': [ [ 0, 0, 10 ], [ 0, 1, 8 ], [ 1, 1, 1 ] ] },
	{ 'tc': ratio_less_than_one, 'N': 2, 'ncols': 2, 'A': [ [ 0, 0, 1 ], [ 0, 1, 2 ], [ 1, 0, 3 ], [ 1, 1, 4 ] ], 'AF': [ [ 0, 0, 5 ], [ 0, 1, 6 ], [ 1, 1, 8 ] ] },
	{ 'tc': ncols_less_than_n, 'N': 3, 'ncols': 2, 'A': [ [ 0, 0, 4 ], [ 0, 1, 2 ], [ 0, 2, 99 ], [ 1, 0, 1 ], [ 1, 1, 5 ], [ 1, 2, 99 ], [ 2, 0, 3 ], [ 2, 1, 6 ], [ 2, 2, 99 ] ], 'AF': [ [ 0, 0, 4 ], [ 0, 1, 2 ], [ 0, 2, 99 ], [ 1, 1, 5 ], [ 1, 2, 99 ], [ 2, 2, 99 ] ] },
	{ 'tc': large_values, 'N': 2, 'ncols': 2, 'A': [ [ 0, 0, 1e100 ], [ 0, 1, 2e100 ], [ 1, 0, 3e100 ], [ 1, 1, 4e100 ] ], 'AF': [ [ 0, 0, 6e100 ], [ 0, 1, 5e100 ], [ 1, 1, 8e100 ] ] }
];


// TESTS //

test( 'dla_gerpvgrw: matches reference fixtures', function t() {
	let r;
	let c;
	let i;
	for ( i = 0; i < CASES.length; i++ ) {
		c = CASES[ i ];
		r = dla_gerpvgrw( c.N, c.ncols, mat4( c.A ), 1, 4, 0, mat4( c.AF ), 1, 4, 0 );
		approxEqual( r, c.tc.result, 1e-14, c.tc.name );
		if ( c.tc.N !== void 0 ) {
			assert.strictEqual( c.N, c.tc.N, c.tc.name + ' N' );
			assert.strictEqual( c.ncols, c.tc.ncols, c.tc.name + ' ncols' );
		}
	}
});

test( 'dla_gerpvgrw: main export is a function', function t() {
	assert.strictEqual( typeof dla_gerpvgrw, 'function', 'is a function' );
});

test( 'dla_gerpvgrw: throws RangeError for negative N', function t() {
	assert.throws( function f() {
		dla_gerpvgrw( -1, 1, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0 );
	}, RangeError );
});

test( 'dla_gerpvgrw: N=0 returns 1', function t() {
	const A = new Float64Array( 0 );
	const AF = new Float64Array( 0 );
	const r = dla_gerpvgrw( 0, 0, A, 1, 1, 0, AF, 1, 1, 0 );
	assert.strictEqual( r, 1.0 );
});

test( 'dla_gerpvgrw: ncols=0 returns 1', function t() {
	const A = new Float64Array( [ 1, 2, 3, 4 ] );
	const AF = new Float64Array( [ 1, 2, 3, 4 ] );
	const r = dla_gerpvgrw( 2, 0, A, 1, 2, 0, AF, 1, 2, 0 );
	assert.strictEqual( r, 1.0 );
});

test( 'dla_gerpvgrw: 1x1 unit ratio', function t() {
	// A = [3], AF (U) = [3] -> amax=3, umax=3, ratio=1
	const A = new Float64Array( [ 3 ] );
	const AF = new Float64Array( [ 3 ] );
	const r = dla_gerpvgrw( 1, 1, A, 1, 1, 0, AF, 1, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

test( 'dla_gerpvgrw: 1x1 with growth (amax<umax)', function t() {
	// A = [1], AF = [2] -> amax=1, umax=2, ratio=0.5
	const A = new Float64Array( [ 1 ] );
	const AF = new Float64Array( [ 2 ] );
	const r = dla_gerpvgrw( 1, 1, A, 1, 1, 0, AF, 1, 1, 0 );
	approxEqual( r, 0.5, 1e-12, 'rpvgrw' );
});

test( 'dla_gerpvgrw: 1x1 zero U column does not modify rpvgrw', function t() {
	// umax=0 branch - rpvgrw stays 1
	const A = new Float64Array( [ 5 ] );
	const AF = new Float64Array( [ 0 ] );
	const r = dla_gerpvgrw( 1, 1, A, 1, 1, 0, AF, 1, 1, 0 );
	assert.strictEqual( r, 1.0 );
});

test( 'dla_gerpvgrw: 3x3 column-major basic case', function t() {
	// A and AF identical -> ratio 1 per column.
	const N = 3;
	const A = new Float64Array( [ 2, 1, 1, 0, 3, 2, 0, 0, 4 ] ); // upper triangular, col-major
	const AF = new Float64Array( [ 2, 1, 1, 0, 3, 2, 0, 0, 4 ] );
	const r = dla_gerpvgrw( N, N, A, 1, N, 0, AF, 1, N, 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

test( 'dla_gerpvgrw: 3x3 with growth in column 1', function t() {
	// Engineer column-1 (j=1) growth: AF[0,1]=20, but only 5 in A col 1 -> ratio 0.25
	const N = 3;
	const A = new Float64Array( [ 1, 0, 0, 5, 1, 0, 0, 0, 1 ] );
	const AF = new Float64Array( [ 1, 0, 0, 20, 1, 0, 0, 0, 1 ] );
	const r = dla_gerpvgrw( N, N, A, 1, N, 0, AF, 1, N, 0 );
	approxEqual( r, 0.25, 1e-12, 'rpvgrw' );
});

test( 'dla_gerpvgrw: ncols < N (process subset of columns)', function t() {
	// 4x4 matrix, only first 2 cols processed.
	const N = 4;
	const A = new Float64Array([
		1, 0, 0, 0,
		2, 1, 0, 0,
		9, 9, 1, 0,
		9, 9, 9, 1
	]);
	const AF = new Float64Array([
		1, 0, 0, 0,
		2, 1, 0, 0,
		9, 9, 1, 0,
		9, 9, 9, 1
	]);
	const r = dla_gerpvgrw( N, 2, A, 1, N, 0, AF, 1, N, 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

test( 'dla_gerpvgrw: large values -> ratio 0.5', function t() {
	// 2x2: A col0=[1e10, 0], AF col0=[2e10, 0] -> ratio 0.5
	const N = 2;
	const A = new Float64Array( [ 1e10, 0, 0, 1 ] );
	const AF = new Float64Array( [ 2e10, 0, 0, 1 ] );
	const r = dla_gerpvgrw( N, 2, A, 1, N, 0, AF, 1, N, 0 );
	approxEqual( r, 0.5, 1e-12, 'rpvgrw' );
});

test( 'dla_gerpvgrw: zero U column in middle does not corrupt rpvgrw', function t() {
	const N = 3;
	const A = new Float64Array( [ 1, 0, 0, 4, 1, 0, 0, 0, 1 ] );

	// AF[*,1] entirely zero in upper triangle -> umax=0, branch skipped
	const AF = new Float64Array( [ 1, 0, 0, 0, 0, 0, 0, 0, 1 ] );
	const r = dla_gerpvgrw( N, N, A, 1, N, 0, AF, 1, N, 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

test( 'dla_gerpvgrw: respects offsets and strides', function t() {
	// 2x2 with leading-dim padding: pretend LDA=4, only top 2 rows used.
	const N = 2;
	const A = new Float64Array( [ 1, 0, 0, 0, 0, 1, 0, 0 ] ); // col-major, LDA=4
	const AF = new Float64Array( [ 1, 0, 0, 0, 0, 1, 0, 0 ] );

	// strideA1=1, strideA2=4, offset=0
	const r = dla_gerpvgrw( N, N, A, 1, 4, 0, AF, 1, 4, 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

test( 'dla_gerpvgrw: respects nonzero offsets', function t() {
	const N = 2;

	// A starts at offset 2 in a longer buffer.
	const A = new Float64Array( [ 99, 99, 1, 0, 0, 1 ] );
	const AF = new Float64Array( [ 99, 99, 2, 0, 0, 4 ] );
	const r = dla_gerpvgrw( N, N, A, 1, N, 2, AF, 1, N, 2 );

	// Col 0: amax=1, umax=2 -> 0.5; col 1: amax=1, umax=4 -> 0.25; min=0.25
	approxEqual( r, 0.25, 1e-12, 'rpvgrw' );
});

test( 'dla_gerpvgrw: signs do not matter (uses abs)', function t() {
	const N = 2;
	const A = new Float64Array( [ -3, 0, 0, -2 ] );
	const AF = new Float64Array( [ -3, 0, 0, -2 ] );
	const r = dla_gerpvgrw( N, N, A, 1, N, 0, AF, 1, N, 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

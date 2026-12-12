/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zla_gerpvgrw from './../lib/strided.js';
import basic3x3 from './fixtures/basic_3x3.json' with { type: 'json' };
import ncolsZero from './fixtures/ncols_zero.json' with { type: 'json' };
import oneByOne from './fixtures/one_by_one.json' with { type: 'json' };
import oneByOneGrowth from './fixtures/one_by_one_growth.json' with { type: 'json' };
import zeroUColumn from './fixtures/zero_u_column.json' with { type: 'json' };
import ratioLessThanOne from './fixtures/ratio_less_than_one.json' with { type: 'json' };
import ncolsLessThanN from './fixtures/ncols_less_than_n.json' with { type: 'json' };
import purelyImaginary from './fixtures/purely_imaginary.json' with { type: 'json' };
import largeValues from './fixtures/large_values.json' with { type: 'json' };


// VARIABLES //

const LDA = 4;


// Inputs from test/fortran/test_zla_gerpvgrw.f90 (LDA = LDAF = 4):
const BASIC_A = [
	[ 1, 1, 6, 1 ], [ 1, 2, 2, 0 ], [ 1, 3, 1, 1 ],
	[ 2, 1, 2, 3 ], [ 2, 2, 5, 2 ], [ 2, 3, 3, 0 ],
	[ 3, 1, 1, 0 ], [ 3, 2, 3, 1 ], [ 3, 3, 4, 2 ]
];
const BASIC_AF = [
	[ 1, 1, 6, 1 ], [ 1, 2, 2, 0 ], [ 1, 3, 1, 1 ],
	[ 2, 2, 4, 2 ], [ 2, 3, 2.5, 0 ],
	[ 3, 3, 2, 1 ]
];
const CASES = [
	{
		'tc': basic3x3,
		'N': 3,
		'ncols': 3,
		'A': BASIC_A,
		'AF': BASIC_AF
	},
	{
		'tc': ncolsZero,
		'N': 3,
		'ncols': 0,
		'A': BASIC_A,
		'AF': BASIC_AF
	},
	{
		'tc': oneByOne,
		'N': 1,
		'ncols': 1,
		'A': [ [ 1, 1, 5, 3 ] ],
		'AF': [ [ 1, 1, 5, 3 ] ]
	},
	{
		'tc': oneByOneGrowth,
		'N': 1,
		'ncols': 1,
		'A': [ [ 1, 1, 3, 1 ] ],
		'AF': [ [ 1, 1, 6, 2 ] ]
	},
	{
		'tc': zeroUColumn,
		'N': 3,
		'ncols': 3,
		'A': [
			[ 1, 1, 4, 1 ], [ 1, 3, 3, 0 ],
			[ 2, 1, 2, 0 ], [ 2, 3, 1, 1 ],
			[ 3, 1, 1, 2 ], [ 3, 3, 2, 0 ]
		],
		'AF': [
			[ 1, 1, 4, 1 ], [ 1, 3, 3, 0 ],
			[ 2, 3, 1, 1 ],
			[ 3, 3, 2, 0 ]
		]
	},
	{
		'tc': ratioLessThanOne,
		'N': 2,
		'ncols': 2,
		'A': [ [ 1, 1, 1, 1 ], [ 1, 2, 2, 0 ], [ 2, 1, 3, 0 ], [ 2, 2, 1, 3 ] ],
		'AF': [ [ 1, 1, 5, 3 ], [ 1, 2, 4, 4 ], [ 2, 2, 6, 2 ] ]
	},
	{
		'tc': ncolsLessThanN,
		'N': 3,
		'ncols': 2,
		'A': [
			[ 1, 1, 4, 0 ], [ 1, 2, 2, 1 ], [ 1, 3, 99, 0 ],
			[ 2, 1, 1, 0 ], [ 2, 2, 5, 0 ], [ 2, 3, 99, 0 ],
			[ 3, 1, 3, 0 ], [ 3, 2, 3, 3 ], [ 3, 3, 99, 0 ]
		],
		'AF': [
			[ 1, 1, 4, 0 ], [ 1, 2, 2, 1 ], [ 1, 3, 99, 0 ],
			[ 2, 2, 5, 0 ], [ 2, 3, 99, 0 ],
			[ 3, 3, 99, 0 ]
		]
	},
	{
		'tc': purelyImaginary,
		'N': 2,
		'ncols': 2,
		'A': [ [ 1, 1, 0, 4 ], [ 1, 2, 0, 2 ], [ 2, 1, 0, 6 ], [ 2, 2, 0, 5 ] ],
		'AF': [ [ 1, 1, 0, 8 ], [ 1, 2, 0, 3 ], [ 2, 2, 0, 10 ] ]
	},
	{
		'tc': largeValues,
		'N': 2,
		'ncols': 2,
		'A': [ [ 1, 1, 1e100, 0 ], [ 1, 2, 2e100, 0 ], [ 2, 1, 3e100, 0 ], [ 2, 2, 4e100, 0 ] ],
		'AF': [ [ 1, 1, 6e100, 0 ], [ 1, 2, 5e100, 0 ], [ 2, 2, 8e100, 0 ] ]
	}
];


// FUNCTIONS //

/**
* Builds a column-major `LDA`-by-`LDA` complex matrix (LDA = 4, as in the Fortran test) from 1-based `[ i, j, re, im ]` entries.
*
* @private
* @param {Array} entries - entries
* @returns {Complex128Array} matrix
*/
function mat( entries ) {
	const out = new Float64Array( 2 * LDA * LDA );
	let k;
	let i;
	for ( k = 0; k < entries.length; k++ ) {
		i = 2 * ( ( entries[ k ][ 0 ] - 1 ) + ( LDA * ( entries[ k ][ 1 ] - 1 ) ) );
		out[ i ] = entries[ k ][ 2 ];
		out[ i + 1 ] = entries[ k ][ 3 ];
	}
	return new Complex128Array( out.buffer );
}

function approxEqual( actual, expected, tol, msg ) {
	const abs = Math.abs( actual - expected );
	const ref = ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( abs <= tol * ref, msg + ' got=' + actual + ' expected=' + expected );
}


// TESTS //

test( 'zla_gerpvgrw: main export is a function', function t() {
	assert.strictEqual( typeof zla_gerpvgrw, 'function', 'is a function' );
});

test( 'zla_gerpvgrw: throws RangeError for negative N', function t() {
	assert.throws( function f() {
		zla_gerpvgrw( -1, 1, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0 );
	}, RangeError );
});

test( 'zla_gerpvgrw: N=0 returns 1', function t() {
	const r = zla_gerpvgrw( 0, 0, new Complex128Array( 0 ), 1, 1, 0, new Complex128Array( 0 ), 1, 1, 0 );
	assert.strictEqual( r, 1.0 );
});

test( 'zla_gerpvgrw: ncols=0 returns 1', function t() {
	const A = new Complex128Array( [ 1, 0, 2, 0, 3, 0, 4, 0 ] );
	const AF = new Complex128Array( [ 1, 0, 2, 0, 3, 0, 4, 0 ] );
	const r = zla_gerpvgrw( 2, 0, A, 1, 2, 0, AF, 1, 2, 0 );
	assert.strictEqual( r, 1.0 );
});

test( 'zla_gerpvgrw: 1x1 unit ratio (real)', function t() {
	// CABS1(3+0i)=3 in both -> ratio 1
	const A = new Complex128Array( [ 3, 0 ] );
	const AF = new Complex128Array( [ 3, 0 ] );
	const r = zla_gerpvgrw( 1, 1, A, 1, 1, 0, AF, 1, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

test( 'zla_gerpvgrw: 1x1 with growth', function t() {
	// CABS1(1)=1, CABS1(2)=2 -> 0.5
	const A = new Complex128Array( [ 1, 0 ] );
	const AF = new Complex128Array( [ 2, 0 ] );
	const r = zla_gerpvgrw( 1, 1, A, 1, 1, 0, AF, 1, 1, 0 );
	approxEqual( r, 0.5, 1e-12, 'rpvgrw' );
});

test( 'zla_gerpvgrw: 1x1 zero U column', function t() {
	const A = new Complex128Array( [ 5, 0 ] );
	const AF = new Complex128Array( [ 0, 0 ] );
	const r = zla_gerpvgrw( 1, 1, A, 1, 1, 0, AF, 1, 1, 0 );
	assert.strictEqual( r, 1.0 );
});

test( 'zla_gerpvgrw: purely imaginary 1x1', function t() {
	// CABS1(0+3i)=3, CABS1(0+6i)=6 -> 0.5
	const A = new Complex128Array( [ 0, 3 ] );
	const AF = new Complex128Array( [ 0, 6 ] );
	const r = zla_gerpvgrw( 1, 1, A, 1, 1, 0, AF, 1, 1, 0 );
	approxEqual( r, 0.5, 1e-12, 'rpvgrw' );
});

test( 'zla_gerpvgrw: complex with re+im (CABS1 = |re|+|im|)', function t() {
	// CABS1(3+4i) = 7, CABS1(1+1i)=2 -> ratio 7/2 capped at 1
	// Use one column where AF dominates: A=(1+1i)=2, AF=(3+4i)=7 -> 2/7
	const A = new Complex128Array( [ 1, 1 ] );
	const AF = new Complex128Array( [ 3, 4 ] );
	const r = zla_gerpvgrw( 1, 1, A, 1, 1, 0, AF, 1, 1, 0 );
	approxEqual( r, 2.0 / 7.0, 1e-12, 'rpvgrw' );
});

test( 'zla_gerpvgrw: 3x3 column-major, all upper-triangular', function t() {
	const N = 3;

	// Column-major upper-triangular matrices stored as 9 complex entries (18 floats)

	// A col 0 = (2+0i, 0, 0); col 1 = (1+0i, 3+0i, 0); col 2 = (0, 1+0i, 4+0i)
	const A = new Complex128Array([
		2, 0, 0, 0, 0, 0,
		1, 0, 3, 0, 0, 0,
		0, 0, 1, 0, 4, 0
	]);
	const AF = new Complex128Array([
		2, 0, 0, 0, 0, 0,
		1, 0, 3, 0, 0, 0,
		0, 0, 1, 0, 4, 0
	]);
	const r = zla_gerpvgrw( N, N, A, 1, N, 0, AF, 1, N, 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

test( 'zla_gerpvgrw: 3x3 with growth in column 1', function t() {
	const N = 3;

	// Column 1 of A: max CABS1 = 5 (5+0i in row 0). Column 1 of AF upper (rows 0..1): max CABS1 = 20.
	const A = new Complex128Array([
		1, 0, 0, 0, 0, 0,
		5, 0, 1, 0, 0, 0,
		0, 0, 0, 0, 1, 0
	]);
	const AF = new Complex128Array([
		1, 0, 0, 0, 0, 0,
		20, 0, 1, 0, 0, 0,
		0, 0, 0, 0, 1, 0
	]);
	const r = zla_gerpvgrw( N, N, A, 1, N, 0, AF, 1, N, 0 );
	approxEqual( r, 0.25, 1e-12, 'rpvgrw' );
});

test( 'zla_gerpvgrw: ncols < N (subset of columns)', function t() {
	const N = 3;
	const A = new Complex128Array([
		2, 0, 0, 0, 0, 0,
		1, 0, 3, 0, 0, 0,
		0, 0, 0, 0, 9, 0
	]);
	const AF = new Complex128Array([
		2, 0, 0, 0, 0, 0,
		1, 0, 3, 0, 0, 0,
		0, 0, 0, 0, 9, 0
	]);

	// Process only first 2 columns; column 2's data not consulted
	const r = zla_gerpvgrw( N, 2, A, 1, N, 0, AF, 1, N, 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

test( 'zla_gerpvgrw: large complex values', function t() {
	const N = 2;

	// A col 0: CABS1(1e10+0i)=1e10. AF col 0: CABS1(2e10+0i)=2e10 -> 0.5
	const A = new Complex128Array( [ 1e10, 0, 0, 0, 0, 0, 1, 0 ] );
	const AF = new Complex128Array( [ 2e10, 0, 0, 0, 0, 0, 1, 0 ] );
	const r = zla_gerpvgrw( N, 2, A, 1, N, 0, AF, 1, N, 0 );
	approxEqual( r, 0.5, 1e-12, 'rpvgrw' );
});

test( 'zla_gerpvgrw: zero U column in middle does not corrupt rpvgrw', function t() {
	const N = 3;
	const A = new Complex128Array([
		1, 0, 0, 0, 0, 0,
		4, 0, 1, 0, 0, 0,
		0, 0, 0, 0, 1, 0
	]);
	const AF = new Complex128Array([
		1, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0,  // upper-triangle of col 1 is zero
		0, 0, 0, 0, 1, 0
	]);
	const r = zla_gerpvgrw( N, N, A, 1, N, 0, AF, 1, N, 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

test( 'zla_gerpvgrw: respects nonzero offset', function t() {
	const N = 2;

	// 2 leading complex elements as padding before the matrix.
	const A = new Complex128Array( [ 99, 99, 88, 88, 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const AF = new Complex128Array( [ 99, 99, 88, 88, 2, 0, 0, 0, 0, 0, 4, 0 ] );
	const r = zla_gerpvgrw( N, N, A, 1, N, 2, AF, 1, N, 2 );

	// col0: 1/2=0.5, col1: 1/4=0.25, min=0.25
	approxEqual( r, 0.25, 1e-12, 'rpvgrw' );
});

test( 'zla_gerpvgrw: respects strides (LDA padding)', function t() {
	const N = 2;

	// LDA=3 so col 1 starts at index 3 (not 2)
	const A = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0 ] );
	const AF = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0 ] );
	const r = zla_gerpvgrw( N, N, A, 1, 3, 0, AF, 1, 3, 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

test( 'zla_gerpvgrw: matches the reference fixtures', function t() {
	let c;
	let r;
	let k;
	for ( k = 0; k < CASES.length; k++ ) {
		c = CASES[ k ];
		if ( c.tc.N !== void 0 ) {
			assert.strictEqual( c.N, c.tc.N, c.tc.name + ': N' );
			assert.strictEqual( c.ncols, c.tc.ncols, c.tc.name + ': ncols' );
		}
		r = zla_gerpvgrw( c.N, c.ncols, mat( c.A ), 1, LDA, 0, mat( c.AF ), 1, LDA, 0 );
		approxEqual( r, c.tc.result, 1e-14, c.tc.name );
	}
});

/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import dtpsv from './../lib/strided.js';
import { assertReference, fromHex } from './../../../../test/harness/exact.js';

// FIXTURES //

import upper_n_nonunit from './fixtures/upper_n_nonunit.json' with { type: 'json' };
import lower_n_nonunit from './fixtures/lower_n_nonunit.json' with { type: 'json' };
import upper_t_nonunit from './fixtures/upper_t_nonunit.json' with { type: 'json' };
import lower_t_nonunit from './fixtures/lower_t_nonunit.json' with { type: 'json' };
import upper_n_unit from './fixtures/upper_n_unit.json' with { type: 'json' };
import lower_n_unit from './fixtures/lower_n_unit.json' with { type: 'json' };
import upper_t_unit from './fixtures/upper_t_unit.json' with { type: 'json' };
import lower_t_unit from './fixtures/lower_t_unit.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import n_one_unit from './fixtures/n_one_unit.json' with { type: 'json' };
import stride_2 from './fixtures/stride_2.json' with { type: 'json' };
import neg_stride from './fixtures/neg_stride.json' with { type: 'json' };
import upper_n_zeros from './fixtures/upper_n_zeros.json' with { type: 'json' };
import lower_t_stride_2 from './fixtures/lower_t_stride_2.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

// TESTS //

// Upper triangular 4x4 matrix A:
//   [2  3  4  5]
//   [0  6  7  8]
//   [0  0  9 10]
//   [0  0  0 11]
// Upper packed (column-major): 2, 3, 6, 4, 7, 9, 5, 8, 10, 11

// Lower triangular 4x4 matrix A:
//   [2  0  0  0]
//   [3  6  0  0]
//   [4  7  9  0]
//   [5  8 10 11]
// Lower packed (column-major): 2, 3, 4, 5, 6, 7, 8, 9, 10, 11

test( 'dtpsv: upper_n_nonunit', function t() {
	const tc = upper_n_nonunit;

	// B = A * [1, 2, 3, 4] = [40, 65, 67, 44]
	const AP = new Float64Array( [ 2, 3, 6, 4, 7, 9, 5, 8, 10, 11 ] );
	const x = new Float64Array( [ 40, 65, 67, 44 ] );
	dtpsv( 'upper', 'no-transpose', 'non-unit', 4, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpsv: lower_n_nonunit', function t() {
	const tc = lower_n_nonunit;

	// B = A * [1, 2, 3, 4] = [2, 15, 45, 95]
	const AP = new Float64Array( [ 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 ] );
	const x = new Float64Array( [ 2, 15, 45, 95 ] );
	dtpsv( 'lower', 'no-transpose', 'non-unit', 4, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpsv: upper_t_nonunit', function t() {
	const tc = upper_t_nonunit;

	// B = A^T * [1, 2, 3, 4] = [2, 15, 45, 95] (upper A)
	const AP = new Float64Array( [ 2, 3, 6, 4, 7, 9, 5, 8, 10, 11 ] );
	const x = new Float64Array( [ 2, 15, 45, 95 ] );
	dtpsv( 'upper', 'transpose', 'non-unit', 4, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpsv: lower_t_nonunit', function t() {
	const tc = lower_t_nonunit;

	// B = A^T * [1, 2, 3, 4] = [40, 65, 67, 44] (lower A)
	const AP = new Float64Array( [ 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 ] );
	const x = new Float64Array( [ 40, 65, 67, 44 ] );
	dtpsv( 'lower', 'transpose', 'non-unit', 4, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpsv: upper_n_unit', function t() {
	const tc = upper_n_unit;

	// Unit diag A = [1 3 4 5; 0 1 7 8; 0 0 1 10; 0 0 0 1]

	// B = A * [1,2,3,4] = [39, 55, 43, 4]

	// Diagonal positions have 99 (should be ignored)
	const AP = new Float64Array( [ 99, 3, 99, 4, 7, 99, 5, 8, 10, 99 ] );
	const x = new Float64Array( [ 39, 55, 43, 4 ] );
	dtpsv( 'upper', 'no-transpose', 'unit', 4, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpsv: lower_n_unit', function t() {
	const tc = lower_n_unit;

	// Unit diag A = [1 0 0 0; 3 1 0 0; 4 7 1 0; 5 8 10 1]

	// B = A * [1,2,3,4] = [1, 5, 21, 55]
	const AP = new Float64Array( [ 99, 3, 4, 5, 99, 7, 8, 99, 10, 99 ] );
	const x = new Float64Array( [ 1, 5, 21, 55 ] );
	dtpsv( 'lower', 'no-transpose', 'unit', 4, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpsv: upper_t_unit', function t() {
	const tc = upper_t_unit;

	// Unit diag A = [1 3 4 5; 0 1 7 8; 0 0 1 10; 0 0 0 1]

	// B = A^T * [1,2,3,4] = [1, 5, 21, 55]
	const AP = new Float64Array( [ 99, 3, 99, 4, 7, 99, 5, 8, 10, 99 ] );
	const x = new Float64Array( [ 1, 5, 21, 55 ] );
	dtpsv( 'upper', 'transpose', 'unit', 4, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpsv: lower_t_unit', function t() {
	const tc = lower_t_unit;

	// Unit diag A = [1 0 0 0; 3 1 0 0; 4 7 1 0; 5 8 10 1]

	// B = A^T * [1,2,3,4] = [39, 55, 43, 4]
	const AP = new Float64Array( [ 99, 3, 4, 5, 99, 7, 8, 99, 10, 99 ] );
	const x = new Float64Array( [ 39, 55, 43, 4 ] );
	dtpsv( 'lower', 'transpose', 'unit', 4, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpsv: n_zero', function t() {
	const AP = new Float64Array( [ 2 ] );
	const x = new Float64Array( [ 99.0 ] );
	dtpsv( 'upper', 'no-transpose', 'non-unit', 0, AP, 1, 0, x, 1, 0 );
	assert.equal( x[ 0 ], 99.0 );
});

test( 'dtpsv: n_one', function t() {
	const tc = n_one;

	// N=1: AP=[5], x=[15] => x = 15/5 = 3
	const AP = new Float64Array( [ 5 ] );
	const x = new Float64Array( [ 15 ] );
	dtpsv( 'upper', 'no-transpose', 'non-unit', 1, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpsv: n_one_unit', function t() {
	const tc = n_one_unit;

	// N=1, unit diag: x unchanged = 7
	const AP = new Float64Array( [ 99 ] );
	const x = new Float64Array( [ 7 ] );
	dtpsv( 'lower', 'transpose', 'unit', 1, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpsv: stride_2', function t() {
	const tc = stride_2;

	// Upper, no-trans, non-unit, stride=2
	const AP = new Float64Array( [ 2, 3, 6, 4, 7, 9, 5, 8, 10, 11 ] );
	const x = new Float64Array( [ 40, 0, 65, 0, 67, 0, 44, 0 ] );
	dtpsv( 'upper', 'no-transpose', 'non-unit', 4, AP, 1, 0, x, 2, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpsv: neg_stride', function t() {
	const tc = neg_stride;

	// Lower, no-trans, non-unit, stride=-1

	// Fortran x = [95, 45, 15, 2] with INCX=-1

	// In JS, negative stride means start from end: offsetX = (N-1)*|stride| = 3
	const AP = new Float64Array( [ 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 ] );
	const x = new Float64Array( [ 95, 45, 15, 2 ] );
	dtpsv( 'lower', 'no-transpose', 'non-unit', 4, AP, 1, 0, x, -1, 3 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpsv: upper_n_zeros', function t() {
	const tc = upper_n_zeros;

	// Upper, no-trans, non-unit with zero RHS entries
	const AP = new Float64Array( [ 2, 3, 6, 4, 7, 9, 5, 8, 10, 11 ] );
	const x = new Float64Array( [ 0, 0, 0, 44 ] );
	dtpsv( 'upper', 'no-transpose', 'non-unit', 4, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpsv: lower_t_stride_2', function t() {
	const tc = lower_t_stride_2;

	// Lower, transpose, non-unit, stride=2
	const AP = new Float64Array( [ 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 ] );
	const x = new Float64Array( [ 40, 0, 65, 0, 67, 0, 44, 0 ] );
	dtpsv( 'lower', 'transpose', 'non-unit', 4, AP, 1, 0, x, 2, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});


// ZERO SKIPS (ticket 0156) //

// The reference skips the update of a column whose x entry is zero
// (`IF (X(J).NE.ZERO)`, no-transpose only), so an Inf or NaN in a column that
// a zero of x selects never reaches the result, and a -0 in x is never
// multiplied by a negative diagonal. The Fortran zs_* cases (test_dtpsv.f90)
// use dyadic values, so every summation order gives the same bits; any NaN
// matches any NaN. Entries the call must not read are NaN.

const ZS_DIR = new URL( './fixtures/', import.meta.url );
const ZS_CASES = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return /^zs_.*\.json$/.test( f );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});

/**
* Returns the flags a zero-skip case name encodes.
*
* @private
* @param {string} name - case name
* @returns {Object} flags
*/
function zsFlags( name ) {
	const p = name.split( '_' );
	return {
		'uplo': ( p[ 1 ] === 'u' ) ? 'upper' : 'lower',
		'trans': ( p[ 2 ] === 'n' ) ? 'no-transpose' : 'transpose',
		'diag': ( p[ 3 ] === 'n' ) ? 'non-unit' : 'unit'
	};
}

/**
* Returns the right-hand sides to run a case with: the fixture's stride and, for a unit stride, the reversed vector with a stride of -1. Two guard entries (9) on each side of the vector must come back unchanged.
*
* @private
* @param {Object} tc - test case
* @returns {Array} [ x, strideX, offsetX, expected ]
*/
function zsVectors( tc ) {
	const g = [ '4022000000000000', '4022000000000000' ];
	const out = [ [ Float64Array.from( g.concat( tc.x0, g ), fromHex ), tc.incx, 2, g.concat( tc.x, g ) ] ];
	if ( tc.incx === 1 ) {
		out.push( [ Float64Array.from( g.concat( tc.x0.slice().reverse(), g ), fromHex ), -1, tc.x0.length + 1, g.concat( tc.x.slice().reverse(), g ) ] );
	}
	return out;
}

test( 'strided: zero entries of x skip their columns as in the reference (ticket 0156)', function t() {
	let flags;
	let diag;
	let msg;
	let tc;
	let AP;
	let s;
	let v;
	let i;
	let j;
	let k;
	let p;
	assert.equal( ZS_CASES.length, 30, 'case count' );
	for ( k = 0; k < ZS_CASES.length; k++ ) {
		tc = ZS_CASES[ k ];
		flags = zsFlags( tc.name );

		// Packed positions of the diagonal, poisoned for a unit diagonal:
		diag = [];
		p = 0;
		for ( j = 0; j < 6; j++ ) {
			for ( i = ( flags.uplo === 'upper' ) ? 0 : j; i < ( ( flags.uplo === 'upper' ) ? j + 1 : 6 ); i++ ) {
				if ( i === j ) {
					diag.push( p );
				}
				p += 1;
			}
		}
		for ( s = 1; s >= -1; s -= 2 ) {
			AP = Float64Array.from( tc.AP, fromHex );
			if ( flags.diag === 'unit' ) {
				for ( i = 0; i < diag.length; i++ ) {
					AP[ diag[ i ] ] = NaN;
				}
			}
			if ( s < 0 ) {
				AP.reverse();
			}
			const vs = zsVectors( tc );
			for ( v = 0; v < vs.length; v++ ) {
				msg = tc.name + ' strideAP ' + s + ' strideX ' + vs[ v ][ 1 ];
				dtpsv( flags.uplo, flags.trans, flags.diag, 6, AP, s, ( s < 0 ) ? 20 : 0, vs[ v ][ 0 ], vs[ v ][ 1 ], vs[ v ][ 2 ] );
				assertReference( vs[ v ][ 0 ], vs[ v ][ 3 ], msg );
			}
		}
	}
});

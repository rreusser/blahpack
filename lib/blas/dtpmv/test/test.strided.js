/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import dtpmv from './../lib/strided.js';
import { assertReference, fromHex } from './../../../../test/harness/exact.js';

// FIXTURES //

import upper_notrans_nonunit from './fixtures/upper_notrans_nonunit.json' with { type: 'json' };
import upper_trans_nonunit from './fixtures/upper_trans_nonunit.json' with { type: 'json' };
import upper_notrans_unit from './fixtures/upper_notrans_unit.json' with { type: 'json' };
import lower_notrans_nonunit from './fixtures/lower_notrans_nonunit.json' with { type: 'json' };
import lower_trans_nonunit from './fixtures/lower_trans_nonunit.json' with { type: 'json' };
import stride from './fixtures/stride.json' with { type: 'json' };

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

// 4x4 upper triangular matrix:
//   [ 2  3  5  8 ]
//   [ 0  4  6  9 ]
//   [ 0  0  7 10 ]
//   [ 0  0  0 11 ]
// Upper packed (column-major): 2, 3, 4, 5, 6, 7, 8, 9, 10, 11

// 4x4 lower triangular matrix:
//   [ 2  0  0  0 ]
//   [ 3  5  0  0 ]
//   [ 4  6  8  0 ]
//   [ 7  9 10 11 ]
// Lower packed (column-major): 2, 3, 4, 7, 5, 6, 9, 8, 10, 11

test( 'dtpmv: upper_notrans_nonunit', function t() {
	const tc = upper_notrans_nonunit;
	const AP = new Float64Array( [ 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 ] );
	const x = new Float64Array( [ 1, 2, 3, 4 ] );
	dtpmv( 'upper', 'no-transpose', 'non-unit', 4, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpmv: upper_trans_nonunit', function t() {
	const tc = upper_trans_nonunit;
	const AP = new Float64Array( [ 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 ] );
	const x = new Float64Array( [ 1, 2, 3, 4 ] );
	dtpmv( 'upper', 'transpose', 'non-unit', 4, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpmv: upper_notrans_unit', function t() {
	const tc = upper_notrans_unit;
	const AP = new Float64Array( [ 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 ] );
	const x = new Float64Array( [ 1, 2, 3, 4 ] );
	dtpmv( 'upper', 'no-transpose', 'unit', 4, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpmv: lower_notrans_nonunit', function t() {
	const tc = lower_notrans_nonunit;
	const AP = new Float64Array( [ 2, 3, 4, 7, 5, 6, 9, 8, 10, 11 ] );
	const x = new Float64Array( [ 1, 2, 3, 4 ] );
	dtpmv( 'lower', 'no-transpose', 'non-unit', 4, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpmv: lower_trans_nonunit', function t() {
	const tc = lower_trans_nonunit;
	const AP = new Float64Array( [ 2, 3, 4, 7, 5, 6, 9, 8, 10, 11 ] );
	const x = new Float64Array( [ 1, 2, 3, 4 ] );
	dtpmv( 'lower', 'transpose', 'non-unit', 4, AP, 1, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtpmv: n_zero', function t() {
	const AP = new Float64Array( [ 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 ] );
	const x = new Float64Array( [ 99.0 ] );
	dtpmv( 'upper', 'no-transpose', 'non-unit', 0, AP, 1, 0, x, 1, 0 );
	assert.equal( x[ 0 ], 99.0 );
});

test( 'dtpmv: stride', function t() {
	const tc = stride;
	const AP = new Float64Array( [ 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 ] );
	const x = new Float64Array( [ 1, 0, 2, 0, 3, 0, 4, 0 ] );
	dtpmv( 'upper', 'no-transpose', 'non-unit', 4, AP, 1, 0, x, 2, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});


// ZERO SKIPS (ticket 0156) //

// The reference skips the update of a column whose x entry is zero
// (`IF (X(J).NE.ZERO)`, no-transpose only), so an Inf or NaN in a column that
// a zero of x selects never reaches the result, and a -0 in x is never
// multiplied by a negative diagonal. The Fortran zs_* cases (test_dtpmv.f90)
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
				dtpmv( flags.uplo, flags.trans, flags.diag, 6, AP, s, ( s < 0 ) ? 20 : 0, vs[ v ][ 0 ], vs[ v ][ 1 ], vs[ v ][ 2 ] );
				assertReference( vs[ v ][ 0 ], vs[ v ][ 3 ], msg );
			}
		}
	}
});

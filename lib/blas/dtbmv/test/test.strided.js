/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import dtbmv from './../lib/strided.js';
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

// Upper triangular band matrix (K=1, LDA=2):
//   [ 2  3  0  0 ]  band: row0=superdiag, row1=diag
//   [ 0  4  5  0 ]
//   [ 0  0  6  7 ]
//   [ 0  0  0  8 ]
// Band storage (column-major, LDA=2): [0,2, 3,4, 5,6, 7,8]

// Lower triangular band matrix (K=1, LDA=2):
//   [ 2  0  0  0 ]  band: row0=diag, row1=subdiag
//   [ 3  4  0  0 ]
//   [ 0  5  6  0 ]
//   [ 0  0  7  8 ]
// Band storage (column-major, LDA=2): [2,3, 4,5, 6,7, 8,0]

test( 'dtbmv: upper_notrans_nonunit', function t() {
	const tc = upper_notrans_nonunit;
	const A = new Float64Array( [ 0, 2, 3, 4, 5, 6, 7, 8 ] );
	const x = new Float64Array( [ 1, 2, 3, 4 ] );
	dtbmv( 'upper', 'no-transpose', 'non-unit', 4, 1, A, 1, 2, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtbmv: upper_trans_nonunit', function t() {
	const tc = upper_trans_nonunit;
	const A = new Float64Array( [ 0, 2, 3, 4, 5, 6, 7, 8 ] );
	const x = new Float64Array( [ 1, 2, 3, 4 ] );
	dtbmv( 'upper', 'transpose', 'non-unit', 4, 1, A, 1, 2, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtbmv: upper_notrans_unit', function t() {
	const tc = upper_notrans_unit;
	const A = new Float64Array( [ 0, 2, 3, 4, 5, 6, 7, 8 ] );
	const x = new Float64Array( [ 1, 2, 3, 4 ] );
	dtbmv( 'upper', 'no-transpose', 'unit', 4, 1, A, 1, 2, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtbmv: lower_notrans_nonunit', function t() {
	const tc = lower_notrans_nonunit;
	const A = new Float64Array( [ 2, 3, 4, 5, 6, 7, 8, 0 ] );
	const x = new Float64Array( [ 1, 2, 3, 4 ] );
	dtbmv( 'lower', 'no-transpose', 'non-unit', 4, 1, A, 1, 2, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtbmv: lower_trans_nonunit', function t() {
	const tc = lower_trans_nonunit;
	const A = new Float64Array( [ 2, 3, 4, 5, 6, 7, 8, 0 ] );
	const x = new Float64Array( [ 1, 2, 3, 4 ] );
	dtbmv( 'lower', 'transpose', 'non-unit', 4, 1, A, 1, 2, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtbmv: n_zero', function t() {
	const x = new Float64Array( [ 99.0 ] );
	const A = new Float64Array( [ 2, 3, 4, 5, 6, 7, 8, 0 ] );
	dtbmv( 'upper', 'no-transpose', 'non-unit', 0, 1, A, 1, 2, 0, x, 1, 0 );
	assert.equal( x[ 0 ], 99.0 );
});

test( 'dtbmv: stride', function t() {
	const tc = stride;
	const A = new Float64Array( [ 0, 2, 3, 4, 5, 6, 7, 8 ] );
	const x = new Float64Array( [ 1, 0, 2, 0, 3, 0, 4, 0 ] );
	dtbmv( 'upper', 'no-transpose', 'non-unit', 4, 1, A, 1, 2, 0, x, 2, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});


// ZERO SKIPS (ticket 0156) //

// The reference skips the update of a column whose x entry is zero
// (`IF (X(J).NE.ZERO)`, no-transpose only), so an Inf or NaN in a column that
// a zero of x selects never reaches the result, and a -0 in x is never
// multiplied by a negative diagonal. The Fortran zs_* cases (test_dtbmv.f90)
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

// [ strideA1, strideA2, offsetA ] for a 3x6 band matrix in an 18-element buffer:
const ZS_LAYOUTS = [
	[ 1, 3, 0 ],
	[ 6, 1, 0 ],
	[ -1, -3, 17 ]
];

test( 'strided: zero entries of x skip their columns as in the reference (ticket 0156)', function t() {
	let layout;
	let flags;
	let read;
	let msg;
	let tc;
	let AB;
	let d;
	let v;
	let i;
	let j;
	let k;
	let l;
	assert.equal( ZS_CASES.length, 30, 'case count' );
	for ( k = 0; k < ZS_CASES.length; k++ ) {
		tc = ZS_CASES[ k ];
		flags = zsFlags( tc.name );
		d = ( flags.uplo === 'upper' ) ? tc.K : 0;
		for ( l = 0; l < ZS_LAYOUTS.length; l++ ) {
			layout = ZS_LAYOUTS[ l ];
			AB = new Float64Array( 18 ).fill( NaN );
			for ( j = 0; j < 6; j++ ) {
				for ( i = 0; i <= tc.K; i++ ) {
					read = ( flags.uplo === 'upper' ) ? ( j + i >= tc.K ) : ( i + j <= 5 );
					if ( read && ( i !== d || flags.diag === 'non-unit' ) ) {
						AB[ layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) ] = fromHex( tc.AB[ i + ( 3 * j ) ] );
					}
				}
			}
			const vs = zsVectors( tc );
			for ( v = 0; v < vs.length; v++ ) {
				msg = tc.name + ' layout ' + layout.join( ',' ) + ' strideX ' + vs[ v ][ 1 ];
				dtbmv( flags.uplo, flags.trans, flags.diag, 6, tc.K, AB, layout[ 0 ], layout[ 1 ], layout[ 2 ], vs[ v ][ 0 ], vs[ v ][ 1 ], vs[ v ][ 2 ] );
				assertReference( vs[ v ][ 0 ], vs[ v ][ 3 ], msg );
			}
		}
	}
});

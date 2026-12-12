/* eslint-disable no-restricted-syntax */


// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import dtbsv from './../lib/strided.js';
import { assertReference, fromHex } from './../../../../test/harness/exact.js';
import upper_N_nonunit_k1 from './fixtures/upper_n_nonunit_k1.json' with { type: 'json' };
import lower_N_nonunit_k1 from './fixtures/lower_n_nonunit_k1.json' with { type: 'json' };
import upper_T_nonunit_k1 from './fixtures/upper_t_nonunit_k1.json' with { type: 'json' };
import lower_T_nonunit_k1 from './fixtures/lower_t_nonunit_k1.json' with { type: 'json' };
import upper_N_unit_k1 from './fixtures/upper_n_unit_k1.json' with { type: 'json' };
import lower_N_unit_k1 from './fixtures/lower_n_unit_k1.json' with { type: 'json' };
import upper_N_nonunit_k2 from './fixtures/upper_n_nonunit_k2.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import upper_stride2 from './fixtures/upper_stride2.json' with { type: 'json' };
import lower_neg_stride from './fixtures/lower_neg_stride.json' with { type: 'json' };
import lower_T_nonunit_k2 from './fixtures/lower_t_nonunit_k2.json' with { type: 'json' };
import upper_T_nonunit_k2_stride2 from './fixtures/upper_t_nonunit_k2_stride2.json' with { type: 'json' };
const strided = dtbsv;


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

test( 'dtbsv: N=0 returns immediately', function t() {
	const A = new Float64Array( 1 );
	const x = new Float64Array( [ 42.0 ] );
	dtbsv( 'upper', 'no-transpose', 'non-unit', 0, 0, A, 1, 1, 0, x, 1, 0 );
	assert.equal( x[ 0 ], 42.0 );
});

test( 'dtbsv: upper_N_nonunit_k1', function t() {
	// Full A = [2 3 0 0; 0 5 6 0; 0 0 8 9; 0 0 0 11]
	// Band storage (K=1, col-major, LDAB=2):
	//   Row 0: superdiag [0, 3, 6, 9]
	//   Row 1: diagonal  [2, 5, 8, 11]
	const AB = new Float64Array([
		0.0,
		2.0,   // col 0
		3.0,
		5.0,   // col 1
		6.0,
		8.0,   // col 2
		9.0,
		11.0   // col 3
	]);

	// B = A*[1,1,1,1] = [5, 11, 17, 11]
	const x = new Float64Array( [ 5.0, 11.0, 17.0, 11.0 ] );
	dtbsv( 'upper', 'no-transpose', 'non-unit', 4, 1, AB, 1, 2, 0, x, 1, 0 );
	assertArrayClose( x, upper_N_nonunit_k1.x, 1e-14, 'x' );
});

test( 'dtbsv: lower_N_nonunit_k1', function t() {
	// Full A = [2 0 0 0; 1 5 0 0; 0 4 8 0; 0 0 7 11]
	// Band storage (K=1, col-major, LDAB=2):
	//   Row 0: diagonal  [2, 5, 8, 11]
	//   Row 1: subdiag   [1, 4, 7, 0]
	const AB = new Float64Array([
		2.0,
		1.0,   // col 0
		5.0,
		4.0,   // col 1
		8.0,
		7.0,   // col 2
		11.0,
		0.0   // col 3
	]);
	const x = new Float64Array( [ 2.0, 6.0, 12.0, 18.0 ] );
	dtbsv( 'lower', 'no-transpose', 'non-unit', 4, 1, AB, 1, 2, 0, x, 1, 0 );
	assertArrayClose( x, lower_N_nonunit_k1.x, 1e-14, 'x' );
});

test( 'dtbsv: upper_T_nonunit_k1', function t() {
	// Same A as upper_N_nonunit_k1
	// A^T = [2 0 0 0; 3 5 0 0; 0 6 8 0; 0 0 9 11]
	// B = A^T*[1,1,1,1] = [2, 8, 14, 20]
	const AB = new Float64Array([
		0.0, 2.0, 3.0, 5.0, 6.0, 8.0, 9.0, 11.0
	]);
	const x = new Float64Array( [ 2.0, 8.0, 14.0, 20.0 ] );
	dtbsv( 'upper', 'transpose', 'non-unit', 4, 1, AB, 1, 2, 0, x, 1, 0 );
	assertArrayClose( x, upper_T_nonunit_k1.x, 1e-14, 'x' );
});

test( 'dtbsv: lower_T_nonunit_k1', function t() {
	// Same A as lower_N_nonunit_k1
	// A^T = [2 1 0 0; 0 5 4 0; 0 0 8 7; 0 0 0 11]
	// B = A^T*[1,1,1,1] = [3, 9, 15, 11]
	const AB = new Float64Array([
		2.0, 1.0, 5.0, 4.0, 8.0, 7.0, 11.0, 0.0
	]);
	const x = new Float64Array( [ 3.0, 9.0, 15.0, 11.0 ] );
	dtbsv( 'lower', 'transpose', 'non-unit', 4, 1, AB, 1, 2, 0, x, 1, 0 );
	assertArrayClose( x, lower_T_nonunit_k1.x, 1e-14, 'x' );
});

test( 'dtbsv: upper_N_unit_k1', function t() {
	// Full (unit diag): [1 3 0 0; 0 1 6 0; 0 0 1 9; 0 0 0 1]
	// B = [4, 7, 10, 1]
	const AB = new Float64Array([
		0.0, 99.0, 3.0, 99.0, 6.0, 99.0, 9.0, 99.0
	]);
	const x = new Float64Array( [ 4.0, 7.0, 10.0, 1.0 ] );
	dtbsv( 'upper', 'no-transpose', 'unit', 4, 1, AB, 1, 2, 0, x, 1, 0 );
	assertArrayClose( x, upper_N_unit_k1.x, 1e-14, 'x' );
});

test( 'dtbsv: lower_N_unit_k1', function t() {
	// Full (unit diag): [1 0 0 0; 1 1 0 0; 0 4 1 0; 0 0 7 1]
	// B = [1, 2, 5, 8]
	const AB = new Float64Array([
		99.0, 1.0, 99.0, 4.0, 99.0, 7.0, 99.0, 0.0
	]);
	const x = new Float64Array( [ 1.0, 2.0, 5.0, 8.0 ] );
	dtbsv( 'lower', 'no-transpose', 'unit', 4, 1, AB, 1, 2, 0, x, 1, 0 );
	assertArrayClose( x, lower_N_unit_k1.x, 1e-14, 'x' );
});

test( 'dtbsv: upper_N_nonunit_k2', function t() {
	// Full:
	//   [1  2  3  0  0]
	//   [0  4  5  6  0]
	//   [0  0  7  8  9]
	//   [0  0  0 10 11]
	//   [0  0  0  0 12]
	// Band storage (K=2, LDAB=3, col-major):
	//   Row 0: 2nd superdiag [0, 0, 3, 6, 9]
	//   Row 1: 1st superdiag [0, 2, 5, 8, 11]
	//   Row 2: diagonal      [1, 4, 7, 10, 12]
	const AB = new Float64Array([
		0.0,
		0.0,
		1.0,  // col 0
		0.0,
		2.0,
		4.0,  // col 1
		3.0,
		5.0,
		7.0,  // col 2
		6.0,
		8.0,
		10.0, // col 3
		9.0,
		11.0,
		12.0 // col 4
	]);

	// B = A*[1,1,1,1,1] = [6, 15, 24, 21, 12]
	const x = new Float64Array( [ 6.0, 15.0, 24.0, 21.0, 12.0 ] );
	dtbsv( 'upper', 'no-transpose', 'non-unit', 5, 2, AB, 1, 3, 0, x, 1, 0 );
	assertArrayClose( x, upper_N_nonunit_k2.x, 1e-14, 'x' );
});

test( 'dtbsv: n_one', function t() {
	const AB = new Float64Array( [ 3.0 ] );
	const x = new Float64Array( [ 9.0 ] );
	dtbsv( 'upper', 'no-transpose', 'non-unit', 1, 0, AB, 1, 1, 0, x, 1, 0 );
	assertArrayClose( x, n_one.x, 1e-14, 'x' );
});

test( 'dtbsv: upper_stride2', function t() {
	// Full: [2 1 0; 0 3 1; 0 0 4], K=1
	// B = [3, 4, 4], stride 2
	const AB = new Float64Array([
		0.0, 2.0, 1.0, 3.0, 1.0, 4.0
	]);
	const x = new Float64Array( [ 3.0, 0.0, 4.0, 0.0, 4.0 ] );
	dtbsv( 'upper', 'no-transpose', 'non-unit', 3, 1, AB, 1, 2, 0, x, 2, 0 );
	assertArrayClose( x, upper_stride2.x, 1e-14, 'x' );
});

test( 'dtbsv: lower_neg_stride', function t() {
	// Full: [2 0 0; 3 4 0; 0 5 6], K=1
	// B = [2, 7, 11], incx=-1
	// Fortran stores x(3)=b(1), x(2)=b(2), x(1)=b(3)
	const AB = new Float64Array([
		2.0, 3.0, 4.0, 5.0, 6.0, 0.0
	]);

	// In JS with strideX=-1 and offsetX=2: x[2]=b[0], x[1]=b[1], x[0]=b[2]
	const x = new Float64Array( [ 11.0, 7.0, 2.0 ] );
	dtbsv( 'lower', 'no-transpose', 'non-unit', 3, 1, AB, 1, 2, 0, x, -1, 2 );
	assertArrayClose( x, lower_neg_stride.x, 1e-14, 'x' );
});

test( 'dtbsv: lower_T_nonunit_k2', function t() {
	// Full L: [2 0 0 0 0; 1 4 0 0 0; 3 5 6 0 0; 0 2 7 8 0; 0 0 1 3 10]
	// Band storage (K=2, LDAB=3, col-major):
	//   Row 0: diagonal   [2, 4, 6, 8, 10]
	//   Row 1: 1st subdiag [1, 5, 7, 3, 0]
	//   Row 2: 2nd subdiag [3, 2, 1, 0, 0]
	// L^T*[1,1,1,1,1] = [6, 11, 14, 11, 10]
	const AB = new Float64Array([
		2.0,
		1.0,
		3.0,  // col 0
		4.0,
		5.0,
		2.0,  // col 1
		6.0,
		7.0,
		1.0,  // col 2
		8.0,
		3.0,
		0.0,  // col 3
		10.0,
		0.0,
		0.0  // col 4
	]);
	const x = new Float64Array( [ 6.0, 11.0, 14.0, 11.0, 10.0 ] );
	dtbsv( 'lower', 'transpose', 'non-unit', 5, 2, AB, 1, 3, 0, x, 1, 0 );
	assertArrayClose( x, lower_T_nonunit_k2.x, 1e-14, 'x' );
});

test( 'dtbsv: upper_T_nonunit_k2_stride2', function t() {
	// Same A as upper_N_nonunit_k2
	// A^T*[1,1,1,1,1] = [1, 6, 15, 24, 32]
	const AB = new Float64Array([
		0.0,
		0.0,
		1.0,
		0.0,
		2.0,
		4.0,
		3.0,
		5.0,
		7.0,
		6.0,
		8.0,
		10.0,
		9.0,
		11.0,
		12.0
	]);
	const x = new Float64Array( [ 1.0, 0.0, 6.0, 0.0, 15.0, 0.0, 24.0, 0.0, 32.0 ] );
	dtbsv( 'upper', 'transpose', 'non-unit', 5, 2, AB, 1, 3, 0, x, 2, 0 );
	assertArrayClose( x, upper_T_nonunit_k2_stride2.x, 1e-14, 'x' );
});


// NDARRAY VALIDATION TESTS //

test( 'strided: throws TypeError for invalid uplo', function t() {
	const AB = new Float64Array( [ 0.0, 2.0, 3.0, 5.0 ] );
	const x = new Float64Array( [ 1, 2 ] );
	assert.throws( function f() {
		strided( 'foo', 'no-transpose', 'non-unit', 2, 1, AB, 1, 2, 0, x, 1, 0 );
	}, TypeError );
});

test( 'strided: throws TypeError for invalid trans', function t() {
	const AB = new Float64Array( [ 0.0, 2.0, 3.0, 5.0 ] );
	const x = new Float64Array( [ 1, 2 ] );
	assert.throws( function f() {
		strided( 'upper', 'foo', 'non-unit', 2, 1, AB, 1, 2, 0, x, 1, 0 );
	}, TypeError );
});

test( 'strided: throws TypeError for invalid diag', function t() {
	const AB = new Float64Array( [ 0.0, 2.0, 3.0, 5.0 ] );
	const x = new Float64Array( [ 1, 2 ] );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', 'foo', 2, 1, AB, 1, 2, 0, x, 1, 0 );
	}, TypeError );
});

test( 'strided: throws RangeError for negative N', function t() {
	const AB = new Float64Array( [ 0.0, 2.0, 3.0, 5.0 ] );
	const x = new Float64Array( [ 1, 2 ] );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', 'non-unit', -1, 1, AB, 1, 2, 0, x, 1, 0 );
	}, RangeError );
});

test( 'strided: throws RangeError for negative K', function t() {
	const AB = new Float64Array( [ 0.0, 2.0, 3.0, 5.0 ] );
	const x = new Float64Array( [ 1, 2 ] );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', 'non-unit', 2, -1, AB, 1, 2, 0, x, 1, 0 );
	}, RangeError );
});

test( 'strided: throws RangeError for strideX=0', function t() {
	const AB = new Float64Array( [ 0.0, 2.0, 3.0, 5.0 ] );
	const x = new Float64Array( [ 1, 2 ] );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', 'non-unit', 2, 1, AB, 1, 2, 0, x, 0, 0 );
	}, RangeError );
});

test( 'strided: N=0 early return', function t() {

	const AB = new Float64Array( 1 );
	const x = new Float64Array( [ 99 ] );
	const out = strided( 'upper', 'no-transpose', 'non-unit', 0, 0, AB, 1, 1, 0, x, 1, 0 ); // eslint-disable-line max-len
	assert.equal( out, x );
	assert.equal( x[ 0 ], 99 );
});


// ZERO SKIPS (ticket 0156) //

// The reference skips the update of a column whose x entry is zero
// (`IF (X(J).NE.ZERO)`, no-transpose only), so an Inf or NaN in a column that
// a zero of x selects never reaches the result, and a -0 in x is never
// multiplied by a negative diagonal. The Fortran zs_* cases (test_dtbsv.f90)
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
				dtbsv( flags.uplo, flags.trans, flags.diag, 6, tc.K, AB, layout[ 0 ], layout[ 1 ], layout[ 2 ], vs[ v ][ 0 ], vs[ v ][ 1 ], vs[ v ][ 2 ] );
				assertReference( vs[ v ][ 0 ], vs[ v ][ 3 ], msg );
			}
		}
	}
});

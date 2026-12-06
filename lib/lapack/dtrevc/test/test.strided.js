/* eslint-disable no-restricted-syntax, max-len */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import dtrevc from './../lib/strided.js';
import battery from './fixtures/battery.json' with { type: 'json' };


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dtrevc.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) { return JSON.parse( line ); } );


// FUNCTIONS //

function findCase( name ) {
	return fixture.find( function find( t ) { return t.name === name; } );
}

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
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' );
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
	assert.equal( actual.length, expected.length, msg + ': length mismatch (' + actual.length + ' vs ' + expected.length + ')' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Build the 4x4 quasi-triangular test matrix T.
* T = [ 1   0.5  0.2  0.1  ]
*     [ 0   2    0.3  0.15 ]
*     [ 0   0    3   -0.5  ]
*     [ 0   0    0.8  3    ]
*/
function buildT4() {
	const N = 4;
	const T = new Float64Array( N * N );
	T[ 0 + 0*N ] = 1.0; T[ 0 + 1*N ] = 0.5; T[ 0 + 2*N ] = 0.2; T[ 0 + 3*N ] = 0.1;
	T[ 1 + 1*N ] = 2.0; T[ 1 + 2*N ] = 0.3; T[ 1 + 3*N ] = 0.15;
	T[ 2 + 2*N ] = 3.0; T[ 2 + 3*N ] = -0.5;
	T[ 3 + 2*N ] = 0.8; T[ 3 + 3*N ] = 3.0;
	return T;
}

/**
* Build the 4x4 all-real upper triangular test matrix T.
*/
function buildT4Real() {
	const N = 4;
	const T = new Float64Array( N * N );
	T[ 0 + 0*N ] = 5.0; T[ 0 + 1*N ] = 1.0; T[ 0 + 2*N ] = 0.5; T[ 0 + 3*N ] = 0.2;
	T[ 1 + 1*N ] = 3.0; T[ 1 + 2*N ] = 0.8; T[ 1 + 3*N ] = 0.3;
	T[ 2 + 2*N ] = 1.0; T[ 2 + 3*N ] = 0.6;
	T[ 3 + 3*N ] = -1.0;
	return T;
}

/**
* Build the 6x6 quasi-triangular test matrix T.
*/
function buildT6() {
	const N = 6;
	const T = new Float64Array( N * N );

	// 2x2 block at (0,0)-(1,1)
	T[ 0 + 0*N ] = 1.0; T[ 0 + 1*N ] = 0.6;
	T[ 1 + 0*N ] = -0.6; T[ 1 + 1*N ] = 1.0;

	// Upper part from rows 0-1
	T[ 0 + 2*N ] = 0.2; T[ 0 + 3*N ] = 0.1; T[ 0 + 4*N ] = 0.3; T[ 0 + 5*N ] = 0.05;
	T[ 1 + 2*N ] = 0.15; T[ 1 + 3*N ] = 0.08; T[ 1 + 4*N ] = 0.12; T[ 1 + 5*N ] = 0.04;

	// Real eigenvalue at (2,2)
	T[ 2 + 2*N ] = 4.0;
	T[ 2 + 3*N ] = 0.5; T[ 2 + 4*N ] = 0.2; T[ 2 + 5*N ] = 0.1;

	// Real eigenvalue at (3,3)
	T[ 3 + 3*N ] = 5.0;
	T[ 3 + 4*N ] = 0.3; T[ 3 + 5*N ] = 0.15;

	// 2x2 block at (4,4)-(5,5)
	T[ 4 + 4*N ] = 7.0; T[ 4 + 5*N ] = 0.5;
	T[ 5 + 4*N ] = -0.5; T[ 5 + 5*N ] = 7.0;
	return T;
}


// TESTS //

test( 'dtrevc: right eigenvectors, all, 4x4', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'right all 4x4' );
	const N = 4;
	const T = buildT4();
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * N );
	const SELECT = new Uint8Array( N );
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'right', 'all', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( VR ), tc.VR, 1e-12, 'VR' );
});

test( 'dtrevc: left eigenvectors, all, 4x4', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'left all 4x4' );
	const N = 4;
	const T = buildT4();
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * N );
	const SELECT = new Uint8Array( N );
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'left', 'all', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( VL ), tc.VL, 1e-12, 'VL' );
});

test( 'dtrevc: both eigenvectors, all, 4x4', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'both all 4x4' );
	const N = 4;
	const T = buildT4();
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * N );
	const SELECT = new Uint8Array( N );
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'both', 'all', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( VR ), tc.VR, 1e-12, 'VR' );
	assertArrayClose( toArray( VL ), tc.VL, 1e-12, 'VL' );
});

test( 'dtrevc: right eigenvectors, selected, 4x4', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'right selected 4x4' );
	const N = 4;
	const T = buildT4();
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * tc.M );
	const SELECT = new Uint8Array( N );
	SELECT[ 0 ] = 1;
	SELECT[ 1 ] = 0;
	SELECT[ 2 ] = 1;
	SELECT[ 3 ] = 1;
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'right', 'selected', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( VR ), tc.VR, 1e-12, 'VR' );
});

test( 'dtrevc: right selected, only the second column of a complex pair', function t() {
	// Fortran counts the pair (M = 3) and standardizes SELECT onto its first column.
	const m = new Int32Array( 1 );
	const tc = findCase( 'right selected second of pair 4x4' );
	const N = 4;
	const T = buildT4();
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * tc.M );
	const SELECT = new Uint8Array( [ 1, 0, 0, 1 ] );
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'right', 'selected', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.deepStrictEqual( Array.from( SELECT ), tc.SELECT, 'SELECT' );
	assertArrayClose( toArray( VR ), tc.VR, 1e-12, 'VR' );
});

test( 'dtrevc: right backtransform, 4x4', function t() {
	const m = new Int32Array( 1 );
	let i;

	const tc = findCase( 'right backtransform 4x4' );
	const N = 4;
	const T = buildT4();
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * N );
	for ( i = 0; i < N; i++ ) {
		VR[ i + i*N ] = 1.0;
	}
	const SELECT = new Uint8Array( N );
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'right', 'backtransform', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( VR ), tc.VR, 1e-12, 'VR' );
});

test( 'dtrevc: right eigenvectors, all real, 4x4', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'right all real 4x4' );
	const N = 4;
	const T = buildT4Real();
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * N );
	const SELECT = new Uint8Array( N );
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'right', 'all', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( VR ), tc.VR, 1e-12, 'VR' );
});

test( 'dtrevc: right eigenvectors, N=1', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'right N=1' );
	const T = new Float64Array( [ 7.0 ] );
	const VL = new Float64Array( 1 );
	const VR = new Float64Array( 1 );
	const SELECT = new Uint8Array( 1 );
	const WORK = new Float64Array( 3 );
	const info = dtrevc( 'right', 'all', SELECT, 1, 0, 1, T, 1, 1, 0, VL, 1, 1, 0, VR, 1, 1, 0, 1, m, WORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( VR ), tc.VR, 1e-12, 'VR' );
});

test( 'dtrevc: left selected complex, 4x4', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'left selected complex 4x4' );
	const N = 4;
	const T = buildT4();
	const VL = new Float64Array( N * tc.M );
	const VR = new Float64Array( N * N );
	const SELECT = new Uint8Array( N );
	SELECT[ 0 ] = 0;
	SELECT[ 1 ] = 0;
	SELECT[ 2 ] = 1;
	SELECT[ 3 ] = 1;
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'left', 'selected', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( VL ), tc.VL, 1e-12, 'VL' );
});

test( 'dtrevc: left backtransform, 4x4', function t() {
	const m = new Int32Array( 1 );
	let i;

	const tc = findCase( 'left backtransform 4x4' );
	const N = 4;
	const T = buildT4();
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * N );
	for ( i = 0; i < N; i++ ) {
		VL[ i + i*N ] = 1.0;
	}
	const SELECT = new Uint8Array( N );
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'left', 'backtransform', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( VL ), tc.VL, 1e-12, 'VL' );
});

test( 'dtrevc: right eigenvectors, all, 6x6 mixed', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'right all 6x6 mixed' );
	const N = 6;
	const T = buildT6();
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * N );
	const SELECT = new Uint8Array( N );
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'right', 'all', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( VR ), tc.VR, 1e-12, 'VR' );
});

test( 'dtrevc: left eigenvectors, all, 6x6 mixed', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'left all 6x6 mixed' );
	const N = 6;
	const T = buildT6();
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * N );
	const SELECT = new Uint8Array( N );
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'left', 'all', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( VL ), tc.VL, 1e-12, 'VL' );
});

test( 'dtrevc: both backtransform, 6x6', function t() {
	const m = new Int32Array( 1 );
	let i;

	const tc = findCase( 'both backtransform 6x6' );
	const N = 6;
	const T = buildT6();
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * N );
	for ( i = 0; i < N; i++ ) {
		VR[ i + i*N ] = 1.0;
		VL[ i + i*N ] = 1.0;
	}
	const SELECT = new Uint8Array( N );
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'both', 'backtransform', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( VR ), tc.VR, 1e-12, 'VR' );
	assertArrayClose( toArray( VL ), tc.VL, 1e-12, 'VL' );
});

test( 'dtrevc: right selected real, 6x6', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'right selected real 6x6' );
	const N = 6;
	const T = buildT6();
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * tc.M );
	const SELECT = new Uint8Array( N );
	SELECT[ 0 ] = 0;
	SELECT[ 1 ] = 0;
	SELECT[ 2 ] = 1;
	SELECT[ 3 ] = 1;
	SELECT[ 4 ] = 0;
	SELECT[ 5 ] = 0;
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'right', 'selected', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( VR ), tc.VR, 1e-12, 'VR' );
});

test( 'dtrevc: left selected complex first, 6x6', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'left selected complex first 6x6' );
	const N = 6;
	const T = buildT6();
	const VL = new Float64Array( N * tc.M );
	const VR = new Float64Array( N * N );
	const SELECT = new Uint8Array( N );
	SELECT[ 0 ] = 1;
	SELECT[ 1 ] = 1;
	SELECT[ 2 ] = 0;
	SELECT[ 3 ] = 0;
	SELECT[ 4 ] = 0;
	SELECT[ 5 ] = 0;
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'left', 'selected', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( VL ), tc.VL, 1e-12, 'VL' );
});

test( 'dtrevc: selected last real eigenvalue (N=3, select only last)', function t() {
	const m = new Int32Array( 1 );

	// 3x3 upper triangular with all real eigenvalues, select only the last
	const N = 3;
	const T = new Float64Array( N * N );
	T[ 0 + 0*N ] = 1.0; T[ 0 + 1*N ] = 0.5; T[ 0 + 2*N ] = 0.2;
	T[ 1 + 1*N ] = 2.0; T[ 1 + 2*N ] = 0.3;
	T[ 2 + 2*N ] = 3.0;
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * 1 );
	const SELECT = new Uint8Array( N );
	SELECT[ 0 ] = 0;
	SELECT[ 1 ] = 0;
	SELECT[ 2 ] = 1;
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'right', 'selected', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, 1, m, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );

	// Last eigenvalue is 3.0; its right eigenvector should be [*, *, 1] normalized
	assert.ok( Math.abs( VR[ 2 ] ) > 0, 'eigenvector component is nonzero' );
});

test( 'dtrevc: N=2 complex pair, right and left', function t() {
	const m = new Int32Array( 1 );

	// 2x2 block with complex eigenvalues
	const N = 2;
	const T = new Float64Array( N * N );
	T[ 0 + 0*N ] = 1.0; T[ 0 + 1*N ] = 2.0;
	T[ 1 + 0*N ] = -3.0; T[ 1 + 1*N ] = 1.0;
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * N );
	const SELECT = new Uint8Array( N );
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'both', 'all', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );

	// Should produce 2 columns for the complex pair
	assert.ok( !isNaN( VR[ 0 ] ), 'VR[0] is a number' );
	assert.ok( !isNaN( VL[ 0 ] ), 'VL[0] is a number' );
});

test( 'dtrevc: left selected with last eigenvalue, 3x3', function t() {
	const m = new Int32Array( 1 );

	// 3x3 upper triangular, select only the last eigenvalue for left eigenvectors
	const N = 3;
	const T = new Float64Array( N * N );
	T[ 0 + 0*N ] = 1.0; T[ 0 + 1*N ] = 0.5; T[ 0 + 2*N ] = 0.2;
	T[ 1 + 1*N ] = 2.0; T[ 1 + 2*N ] = 0.3;
	T[ 2 + 2*N ] = 3.0;
	const VL = new Float64Array( N * 1 );
	const VR = new Float64Array( N * N );
	const SELECT = new Uint8Array( N );
	SELECT[ 0 ] = 0;
	SELECT[ 1 ] = 0;
	SELECT[ 2 ] = 1;
	const WORK = new Float64Array( 3 * N );
	const info = dtrevc( 'left', 'selected', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, 1, m, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	assert.ok( Math.abs( VL[ 2 ] ) > 0, 'eigenvector component is nonzero' );
});

test( 'dtrevc: N=0 quick return', function t() {
	const m = new Int32Array( 1 );

	const T = new Float64Array( 0 );
	const VL = new Float64Array( 0 );
	const VR = new Float64Array( 0 );
	const SELECT = new Uint8Array( 0 );
	const WORK = new Float64Array( 0 );
	m[ 0 ] = -1;
	const info = dtrevc( 'right', 'all', SELECT, 1, 0, 0, T, 1, 0, 0, VL, 1, 0, 0, VR, 1, 0, 0, 0, m, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	assert.strictEqual( m[ 0 ], 0, 'M' );
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for every SIDE x HOWMNY, upper quasi-triangular
// T in real Schur form (1x1 blocks and standardized 2x2 blocks, with a 2x2 block
// first, in the middle, last, several of them, or none) from eight families
// (well conditioned, clustered eigenvalues, off-diagonals up to 1e300, every
// entry below SMLNUM, log-uniform magnitudes, large off-diagonals, nearly equal
// eigenvalues with large off-diagonals, 2x2 blocks with one tiny or huge
// off-diagonal), the input Q (HOWMNY = 'B') or SELECT (HOWMNY = 'S'), and the
// reference outputs VR, VL, M and the standardized SELECT
// (`test/fortran/test_dtrevc.f90`). Each case runs twice: column-major with
// LDT = LDV = N, the entries of T below the subdiagonal, WORK and (HOWMNY =
// 'A' or 'S') VL and VR poisoned with NaN and a sentinel tail past every array;
// the outputs must match the reference bit for bit, except the back-transformed
// vectors of HOWMNY = 'B' (below). Then row-major T with LDT
// > N, VL and VR with a row stride of 2 and a padded column stride, a strided
// SELECT and nonzero offsets, which must agree with the first run bit for bit.
// An array SIDE does not ask for, the columns past M and every padding slot
// must keep their poison.
//
// HOWMNY = 'B' forms Q*x with DGEMV, whose JS kernel sums in another order than
// the reference's (ticket 0133): with the reference-order variant
// (`bench/dgemv-opt/variants/v0-reference.js`) swapped in, every case matches
// bit for bit, and with the JS kernel the back-transformed VL and VR differ by
// up to 1.5 ulps. Those are compared to 4 ulps absolute (every column is
// normalized to a largest entry, or largest |re| + |im|, of one), and M,
// SELECT and the layout invariance stay bit for bit.

const SENTINEL = 4.9896007738368e+291; // 2^969, half of BIGNUM
const SEL_POISON = 7;
const EPS = 2.220446049250313e-16;

/**
* Returns a battery case's number, or a NaN or infinity, from its fixture value.
*
* @private
* @param {*} v - fixture value
* @returns {number} number
*/
function num( v ) {
	return ( v === 'NaN' ) ? NaN : v;
}

/**
* Asserts that back-transformed eigenvectors agree with the reference to a few ulps (ticket 0133).
*
* @private
* @param {Array} actual - computed entries
* @param {Array} expected - reference entries
* @param {string} msg - message
*/
function assertBackTransformClose( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Object.is( actual[ i ], expected[ i ] ) || Math.abs( actual[ i ] - expected[ i ] ) <= 4.0 * EPS, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

/**
* Runs one battery case in a given layout.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout (`sT1`, `sT2`, `oT`, `sV1`, `sV2`, `oV`, `sS`, `oS`, `oW`, `pad`)
* @returns {Object} results
*/
function runBattery( tc, lay ) {
	const N = tc.N;
	const over = ( tc.howmny === 'B' );
	const T = new Float64Array( lay.oT + ( lay.sT1 * N ) + ( lay.sT2 * N ) + lay.pad );
	const VL = new Float64Array( lay.oV + ( lay.sV1 * N ) + ( lay.sV2 * N ) + lay.pad );
	const VR = new Float64Array( lay.oV + ( lay.sV1 * N ) + ( lay.sV2 * N ) + lay.pad );
	const SELECT = new Uint8Array( lay.oS + ( lay.sS * N ) + lay.pad );
	const WORK = new Float64Array( lay.oW + ( 3 * N ) + lay.pad );
	const M = new Int32Array([ -1 ]);
	let info;
	let i;
	let j;
	T.fill( SENTINEL );
	VL.fill( SENTINEL );
	VR.fill( SENTINEL );
	SELECT.fill( SEL_POISON );
	WORK.fill( SENTINEL );
	for ( i = 0; i < 3 * N; i++ ) {
		WORK[ lay.oW + i ] = NaN;
	}
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			T[ lay.oT + ( i * lay.sT1 ) + ( j * lay.sT2 ) ] = ( i <= j + 1 ) ? tc.T[ i + ( j * N ) ] : NaN;
			VL[ lay.oV + ( i * lay.sV1 ) + ( j * lay.sV2 ) ] = ( over && tc.side !== 'R' ) ? tc.Q[ i + ( j * N ) ] : NaN;
			VR[ lay.oV + ( i * lay.sV1 ) + ( j * lay.sV2 ) ] = ( over && tc.side !== 'L' ) ? tc.Q[ i + ( j * N ) ] : NaN;
		}
		SELECT[ lay.oS + ( j * lay.sS ) ] = ( tc.howmny === 'S' ) ? tc.select0[ j ] : SEL_POISON;
	}
	info = dtrevc( { 'R': 'right', 'L': 'left', 'B': 'both' }[ tc.side ], { 'A': 'all', 'B': 'backtransform', 'S': 'selected' }[ tc.howmny ], SELECT, lay.sS, lay.oS, N, T, lay.sT1, lay.sT2, lay.oT, VL, lay.sV1, lay.sV2, lay.oV, VR, lay.sV1, lay.sV2, lay.oV, N, M, WORK, 1, lay.oW ); // eslint-disable-line max-len
	return {
		'info': info,
		'M': M[ 0 ],
		'T': T,
		'VL': VL,
		'VR': VR,
		'SELECT': SELECT,
		'WORK': WORK
	};
}

/**
* Returns the first `ncol` columns of an N-row matrix, column-major, and asserts that every other slot still holds its poison (NaN in the matrix, the sentinel outside it).
*
* @private
* @param {Float64Array} V - buffer
* @param {NonNegativeInteger} N - rows
* @param {NonNegativeInteger} ncol - columns written
* @param {Object} lay - layout
* @param {string} msg - message
* @returns {Array} entries
*/
function gatherV( V, N, ncol, lay, msg ) {
	const out = [];
	let idx;
	let i;
	let j;
	let r;
	for ( idx = 0; idx < V.length; idx++ ) {
		r = idx - lay.oV;
		i = ( r >= 0 ) ? ( r % lay.sV2 ) / lay.sV1 : -1;
		j = ( r >= 0 ) ? Math.floor( r / lay.sV2 ) : -1;
		if ( r >= 0 && Number.isInteger( i ) && i < N && j < N ) {
			if ( j >= ncol ) {
				assert.ok( Number.isNaN( V[ idx ] ), msg + ': column ' + j + ' past the output was written' );
			}
		} else {
			assert.ok( V[ idx ] === SENTINEL, msg + ': slot ' + idx + ' outside the matrix was written (' + V[ idx ] + ')' );
		}
	}
	for ( j = 0; j < ncol; j++ ) {
		for ( i = 0; i < N; i++ ) {
			out.push( V[ lay.oV + ( i * lay.sV1 ) + ( j * lay.sV2 ) ] );
		}
	}
	return out;
}

/**
* Returns the entries of SELECT, and asserts that every other slot still holds its poison.
*
* @private
* @param {Uint8Array} S - buffer
* @param {NonNegativeInteger} N - length
* @param {Object} lay - layout
* @param {string} msg - message
* @returns {Array} entries
*/
function gatherS( S, N, lay, msg ) {
	const out = [];
	let i;
	for ( i = 0; i < S.length; i++ ) {
		if ( i >= lay.oS && ( i - lay.oS ) % lay.sS === 0 && ( i - lay.oS ) / lay.sS < N ) {
			out.push( S[ i ] );
		} else {
			assert.equal( S[ i ], SEL_POISON, msg + ': slot ' + i + ' outside SELECT was written' );
		}
	}
	return out;
}

/**
* Checks one battery run and returns its outputs.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout
* @param {string} msg - message
* @returns {Object} outputs (`M`, `VR`, `VL`, `SELECT`)
*/
function checkRun( tc, lay, msg ) {
	const res = runBattery( tc, lay );
	const ncol = ( tc.howmny === 'B' ) ? tc.N : tc.M;
	const out = {};
	let i;
	assert.equal( res.info, 0, msg + ': info' );
	out.M = res.M;
	out.VR = gatherV( res.VR, tc.N, ( tc.side === 'L' ) ? 0 : ncol, lay, msg + ': VR' );
	out.VL = gatherV( res.VL, tc.N, ( tc.side === 'R' ) ? 0 : ncol, lay, msg + ': VL' );
	out.SELECT = gatherS( res.SELECT, tc.N, lay, msg + ': SELECT' );
	for ( i = lay.oW + ( 3 * tc.N ); i < res.WORK.length; i++ ) {
		assert.ok( res.WORK[ i ] === SENTINEL, msg + ': slot ' + i + ' past WORK was written' );
	}
	for ( i = 0; i < lay.oW; i++ ) {
		assert.ok( res.WORK[ i ] === SENTINEL, msg + ': slot ' + i + ' before WORK was written' );
	}
	return out;
}

test( 'dtrevc.strided: reference battery (VR, VL, M, SELECT; poisoned storage; sentinels; layout invariance)', function t() {
	const unit = {
		'sT1': 1,
		'sT2': 0,
		'oT': 0,
		'sV1': 1,
		'sV2': 0,
		'oV': 0,
		'sS': 1,
		'oS': 0,
		'oW': 0,
		'pad': 3
	};
	const strided = {
		'sT1': 0,
		'sT2': 1,
		'oT': 3,
		'sV1': 2,
		'sV2': 0,
		'oV': 5,
		'sS': 2,
		'oS': 1,
		'oW': 4,
		'pad': 2
	};
	let other;
	let base;
	let cmp;
	let tc;
	let k;
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		unit.sT2 = tc.N;
		unit.sV2 = tc.N;
		strided.sT1 = tc.N + 2;
		strided.sV2 = ( 2 * tc.N ) + 3;
		base = checkRun( tc, unit, tc.name );
		assert.equal( base.M, tc.M, tc.name + ': M' );
		cmp = ( tc.howmny === 'B' ) ? assertBackTransformClose : assert.deepStrictEqual;
		if ( tc.side !== 'L' ) {
			cmp( base.VR, tc.VR.map( num ), tc.name + ': VR' );
		}
		if ( tc.side !== 'R' ) {
			cmp( base.VL, tc.VL.map( num ), tc.name + ': VL' );
		}
		if ( tc.howmny === 'S' ) {
			assert.deepStrictEqual( base.SELECT, tc.select, tc.name + ': SELECT' );
		}
		other = checkRun( tc, strided, tc.name + ': strided' );
		assert.deepStrictEqual( other, base, tc.name + ': strided layout agrees' );
	}
});

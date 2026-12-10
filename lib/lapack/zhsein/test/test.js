/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len */


// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhsein from './../lib/base.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' ); // eslint-disable-line max-len
const lines = readFileSync( path.join( fixtureDir, 'zhsein.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
		return JSON.parse( line );
	} );


// VARIABLES //

const LD = 6;
const TOL = 1.0e-10;


// FUNCTIONS //

/**
* Returns the fixture test case matching the given name.
*
* @private
* @param {string} name - test case name
* @returns {Object} test case
*/
function findCase( name ) {
		return fixture.find( function find( t ) {
		return t.name === name;
	} );
}

/**
* Asserts two numbers are approximately equal.
*
* @private
* @param {number} actual - actual
* @param {number} expected - expected
* @param {number} tol - tolerance
* @param {string} msg - message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' ); // eslint-disable-line max-len
}

/**
* Asserts two arrays are element-wise approximately equal.
*
* @private
* @param {Array} actual - actual
* @param {Array} expected - expected
* @param {number} tol - tolerance
* @param {string} msg - message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Builds an LD x LD column-major Complex128 matrix from (row, col, re, im) entries (1-based).
*
* @private
* @param {Array<Array>} entries - entries
* @returns {Complex128Array} matrix
*/
function makeMatrix( entries ) {
	let r, c, i;
	const H = new Complex128Array( LD * LD );
	const hv = reinterpret( H, 0 );
	for ( i = 0; i < entries.length; i++ ) {
		r = entries[ i ][ 0 ] - 1;
		c = entries[ i ][ 1 ] - 1;
		hv[ 2 * ( r + ( c * LD ) ) ] = entries[ i ][ 2 ];
		hv[ ( 2 * ( r + ( c * LD ) ) ) + 1 ] = entries[ i ][ 3 ];
	}
	return H;
}

/**
* Builds a Complex128 vector of length `n` from (re, im) pairs.
*
* @private
* @param {Array<Array>} pairs - pairs
* @returns {Complex128Array} vector
*/
function makeW( pairs ) {
	let i;
	const w = new Complex128Array( pairs.length );
	const wv = reinterpret( w, 0 );
	for ( i = 0; i < pairs.length; i++ ) {
		wv[ 2 * i ] = pairs[ i ][ 0 ];
		wv[ ( 2 * i ) + 1 ] = pairs[ i ][ 1 ];
	}
	return w;
}

/**
* Extracts column `k` of an LD x LD complex matrix as a 2n-element Float64 array.
*
* @private
* @param {Complex128Array} V - matrix
* @param {NonNegativeInteger} k - column (0-based)
* @param {NonNegativeInteger} n - rows to extract
* @returns {Array} extracted
*/
function column( V, k, n ) {
	const vv = reinterpret( V, 0 );
	const out = [];
	let i;
	for ( i = 0; i < n; i++ ) {
		out.push( vv[ 2 * ( i + ( k * LD ) ) ] );
		out.push( vv[ ( 2 * ( i + ( k * LD ) ) ) + 1 ] );
	}
	return out;
}

/**
* Runs a zhsein test case.
*
* @private
* @param {string} side - side
* @param {string} eigsrc - eigsrc
* @param {Complex128Array} H - matrix
* @param {NonNegativeInteger} N - order
* @param {Complex128Array} w - eigenvalue array
* @param {Uint8Array} SELECT - selection
* @returns {Object} result
*/
function runCase( side, eigsrc, H, N, w, SELECT ) {
	const m = new Int32Array( 1 );
	const VL = new Complex128Array( LD * LD );
	const VR = new Complex128Array( LD * LD );
	const WORK = new Complex128Array( N * N );
	const RWORK = new Float64Array( N );
	const IFAILL = new Int32Array( LD );
	const IFAILR = new Int32Array( LD );
	m[ 0 ] = 0;
	const res = zhsein( side, eigsrc, 'no-init', SELECT, 1, 0, N, H, 1, LD, 0, w, 1, 0, VL, 1, LD, 0, VR, 1, LD, 0, LD, m, WORK, 1, 0, RWORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 ); // eslint-disable-line max-len
	return {
		'info': res,
		'm': m[ 0 ],
		'VL': VL,
		'VR': VR,
		'IFAILL': IFAILL,
		'IFAILR': IFAILR
	};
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
* Converts a reference `IFAILL`/`IFAILR` (as the Fortran fixture prints it: the 1-based index of the eigenvalue whose eigenvector failed, 0 if it converged) to the JS convention (0-based index, -1 if it converged).
*
* @private
* @param {Array} ref - reference values
* @returns {Array} expected JS values
*/
function expectedIfail( ref ) {
	return ref.map( function sub( v ) {
		return v - 1;
	});
}

// TESTS //

test( 'zhsein: is a function', function t() {
	assert.equal( typeof zhsein, 'function', 'is a function' );
} );

test( 'zhsein: right_all_3x3 (0-based IFAILR of eigenvectors that failed to converge)', function t() {
	const tc = findCase( 'right_all_3x3' );
	const H = makeMatrix([
		[ 1, 1, 2.0, 1.0 ], [ 1, 2, 1.0, 0.5 ], [ 1, 3, 0.5, 0.0 ],
		[ 2, 1, 0.1, 0.0 ], [ 2, 2, 3.0, 0.0 ], [ 2, 3, 1.0, -1.0 ],
		[ 3, 2, 0.05, 0.0 ], [ 3, 3, 4.0, -1.0 ]
	]);
	const w = makeW( [ [ 2.0, 1.0 ], [ 3.0, 0.0 ], [ 4.0, -1.0 ] ] );
	const SELECT = new Uint8Array( [ 1, 1, 1 ] );
	const res = runCase( 'right', 'no-source', H, 3, w, SELECT );
	assert.equal( res.info, tc.info, 'info' );
	assert.equal( res.m, tc.m, 'm' );
	assertArrayClose( column( res.VR, 0, 3 ), tc.vr1, TOL, 'vr1' );
	assertArrayClose( column( res.VR, 1, 3 ), tc.vr2, TOL, 'vr2' );
	assertArrayClose( column( res.VR, 2, 3 ), tc.vr3, TOL, 'vr3' );
	assert.deepEqual( toArray( res.IFAILR.slice( 0, 3 ) ), expectedIfail( tc.ifailr ), 'ifailr' );
} );

test( 'zhsein: left_all_3x3 (0-based IFAILL of eigenvectors that failed to converge)', function t() {
	const tc = findCase( 'left_all_3x3' );
	const H = makeMatrix([
		[ 1, 1, 2.0, 1.0 ], [ 1, 2, 1.0, 0.5 ], [ 1, 3, 0.5, 0.0 ],
		[ 2, 1, 0.1, 0.0 ], [ 2, 2, 3.0, 0.0 ], [ 2, 3, 1.0, -1.0 ],
		[ 3, 2, 0.05, 0.0 ], [ 3, 3, 4.0, -1.0 ]
	]);
	const w = makeW( [ [ 2.0, 1.0 ], [ 3.0, 0.0 ], [ 4.0, -1.0 ] ] );
	const SELECT = new Uint8Array( [ 1, 1, 1 ] );
	const res = runCase( 'left', 'no-source', H, 3, w, SELECT );
	assert.equal( res.info, tc.info, 'info' );
	assert.equal( res.m, tc.m, 'm' );
	assertArrayClose( column( res.VL, 0, 3 ), tc.vl1, TOL, 'vl1' );
	assertArrayClose( column( res.VL, 1, 3 ), tc.vl2, TOL, 'vl2' );
	assertArrayClose( column( res.VL, 2, 3 ), tc.vl3, TOL, 'vl3' );
	assert.deepEqual( toArray( res.IFAILL.slice( 0, 3 ) ), expectedIfail( tc.ifaill ), 'ifaill' );
} );

test( 'zhsein: both_4x4 (0-based IFAILL/IFAILR)', function t() {
	const tc = findCase( 'both_4x4' );
	const H = makeMatrix([
		[ 1, 1, 1.0, 0.5 ], [ 1, 2, 0.5, 0.0 ], [ 1, 3, 0.2, 0.1 ], [ 1, 4, 0.1, 0.0 ], // eslint-disable-line max-len
		[ 2, 1, 0.3, 0.0 ], [ 2, 2, 2.0, -0.5 ], [ 2, 3, 0.8, 0.2 ], [ 2, 4, 0.3, 0.1 ], // eslint-disable-line max-len
		[ 3, 2, 0.2, 0.0 ], [ 3, 3, 3.0, 1.0 ], [ 3, 4, 0.7, -0.3 ],
		[ 4, 3, 0.15, 0.0 ], [ 4, 4, 4.0, 0.5 ]
	]);
	const w = makeW( [ [ 1.0, 0.5 ], [ 2.0, -0.5 ], [ 3.0, 1.0 ], [ 4.0, 0.5 ] ] );
	const SELECT = new Uint8Array( [ 1, 1, 1, 1 ] );
	const res = runCase( 'both', 'no-source', H, 4, w, SELECT );
	assert.equal( res.info, tc.info, 'info' );
	assert.equal( res.m, tc.m, 'm' );
	assertArrayClose( column( res.VR, 0, 4 ), tc.vr1, TOL, 'vr1' );
	assertArrayClose( column( res.VR, 1, 4 ), tc.vr2, TOL, 'vr2' );
	assertArrayClose( column( res.VR, 2, 4 ), tc.vr3, TOL, 'vr3' );
	assertArrayClose( column( res.VR, 3, 4 ), tc.vr4, TOL, 'vr4' );
	assertArrayClose( column( res.VL, 0, 4 ), tc.vl1, TOL, 'vl1' );
	assertArrayClose( column( res.VL, 1, 4 ), tc.vl2, TOL, 'vl2' );
	assertArrayClose( column( res.VL, 2, 4 ), tc.vl3, TOL, 'vl3' );
	assertArrayClose( column( res.VL, 3, 4 ), tc.vl4, TOL, 'vl4' );
	assert.deepEqual( toArray( res.IFAILR.slice( 0, 4 ) ), expectedIfail( tc.ifailr ), 'ifailr' );
	assert.deepEqual( toArray( res.IFAILL.slice( 0, 4 ) ), expectedIfail( tc.ifaill ), 'ifaill' );
} );

test( 'zhsein: right_selective_5x5 (IFAILR is -1 for converged eigenvectors)', function t() {
	const tc = findCase( 'right_selective_5x5' );
	const H = makeMatrix([
		[ 1, 1, 1.0, 0.0 ], [ 1, 2, 2.0, 0.0 ], [ 1, 3, 1.0, 0.0 ], [ 1, 4, 3.0, 0.0 ], [ 1, 5, 0.5, 0.0 ], // eslint-disable-line max-len
		[ 2, 2, 2.0, 1.0 ], [ 2, 3, 1.5, 0.0 ], [ 2, 4, 1.0, 0.0 ], [ 2, 5, 0.5, 0.0 ], // eslint-disable-line max-len
		[ 3, 3, 3.0, -1.0 ], [ 3, 4, 2.0, 0.0 ], [ 3, 5, 1.0, 0.0 ],
		[ 4, 4, 4.0, 0.5 ], [ 4, 5, 1.0, 0.0 ],
		[ 5, 5, 5.0, -0.5 ]
	]);
	const w = makeW( [ [ 1.0, 0.0 ], [ 2.0, 1.0 ], [ 3.0, -1.0 ], [ 4.0, 0.5 ], [ 5.0, -0.5 ] ] ); // eslint-disable-line max-len
	const SELECT = new Uint8Array( [ 1, 0, 1, 0, 0 ] );
	const res = runCase( 'right', 'no-source', H, 5, w, SELECT );
	assert.equal( res.info, tc.info, 'info' );
	assert.equal( res.m, tc.m, 'm' );
	assertArrayClose( column( res.VR, 0, 5 ), tc.vr1, TOL, 'vr1' );
	assertArrayClose( column( res.VR, 1, 5 ), tc.vr2, TOL, 'vr2' );
	assert.deepEqual( toArray( res.IFAILR.slice( 0, 2 ) ), expectedIfail( tc.ifailr ), 'ifailr' );
} );

test( 'zhsein: n1_both', function t() {
	const tc = findCase( 'n1_both' );
	const H = makeMatrix( [ [ 1, 1, 3.5, -1.2 ] ] );
	const w = makeW( [ [ 3.5, -1.2 ] ] );
	const SELECT = new Uint8Array( [ 1 ] );
	const res = runCase( 'both', 'no-source', H, 1, w, SELECT );
	assert.equal( res.info, tc.info, 'info' );
	assert.equal( res.m, tc.m, 'm' );
	assertArrayClose( column( res.VR, 0, 1 ), tc.vr1, TOL, 'vr1' );
	assertArrayClose( column( res.VL, 0, 1 ), tc.vl1, TOL, 'vl1' );
} );

test( 'zhsein: both_fromqr_block_5x5', function t() {
	const tc = findCase( 'both_fromqr_block_5x5' );
	const H = makeMatrix([
		[ 1, 1, 2.0, 0.5 ], [ 1, 2, 1.0, 0.0 ], [ 1, 3, 0.5, 0.1 ], [ 1, 4, 0.2, 0.0 ], [ 1, 5, 0.1, 0.0 ], // eslint-disable-line max-len
		[ 2, 1, 0.3, 0.0 ], [ 2, 2, 3.0, -0.5 ], [ 2, 3, 1.0, 0.2 ], [ 2, 4, 0.3, 0.0 ], [ 2, 5, 0.2, 0.0 ], // eslint-disable-line max-len
		[ 3, 2, 0.2, 0.0 ], [ 3, 3, 4.0, 1.0 ], [ 3, 4, 0.4, 0.0 ], [ 3, 5, 0.3, 0.0 ], // eslint-disable-line max-len
		[ 4, 4, 5.0, -1.0 ], [ 4, 5, 1.0, 0.5 ],
		[ 5, 4, 0.3, 0.0 ], [ 5, 5, 6.0, 0.5 ]
	]);
	const w = makeW( [ [ 2.0, 0.5 ], [ 3.0, -0.5 ], [ 4.0, 1.0 ], [ 5.0, -1.0 ], [ 6.0, 0.5 ] ] ); // eslint-disable-line max-len
	const SELECT = new Uint8Array( [ 1, 1, 1, 1, 1 ] );
	const res = runCase( 'both', 'qr', H, 5, w, SELECT );
	assert.equal( res.info, tc.info, 'info' );
	assert.equal( res.m, tc.m, 'm' );
	assertArrayClose( column( res.VR, 0, 5 ), tc.vr1, TOL, 'vr1' );
	assertArrayClose( column( res.VR, 1, 5 ), tc.vr2, TOL, 'vr2' );
	assertArrayClose( column( res.VR, 2, 5 ), tc.vr3, TOL, 'vr3' );
	assertArrayClose( column( res.VR, 3, 5 ), tc.vr4, TOL, 'vr4' );
	assertArrayClose( column( res.VR, 4, 5 ), tc.vr5, TOL, 'vr5' );
	assertArrayClose( column( res.VL, 0, 5 ), tc.vl1, TOL, 'vl1' );
	assertArrayClose( column( res.VL, 1, 5 ), tc.vl2, TOL, 'vl2' );
	assertArrayClose( column( res.VL, 2, 5 ), tc.vl3, TOL, 'vl3' );
	assertArrayClose( column( res.VL, 3, 5 ), tc.vl4, TOL, 'vl4' );
	assertArrayClose( column( res.VL, 4, 5 ), tc.vl5, TOL, 'vl5' );
} );

test( 'zhsein: N=0 returns immediately', function t() {
	const res = runCase( 'both', 'no-source', new Complex128Array( 1 ), 0, new Complex128Array( 1 ), new Uint8Array( [ 0 ] ) ); // eslint-disable-line max-len
	assert.equal( res.info, 0, 'info' );
	assert.equal( res.m, 0, 'm' );
} );

test( 'zhsein: invalid side returns info=-1', function t() {
	const SELECT = new Uint8Array( [ 1 ] );
	const H = makeMatrix( [ [ 1, 1, 1.0, 0.0 ] ] );
	const w = makeW( [ [ 1.0, 0.0 ] ] );
	const res = runCase( 'invalid', 'no-source', H, 1, w, SELECT );
	assert.equal( res.info, -1, 'info' );
} );

test( 'zhsein: invalid eigsrc returns info=-2', function t() {
	const SELECT = new Uint8Array( [ 1 ] );
	const H = makeMatrix( [ [ 1, 1, 1.0, 0.0 ] ] );
	const w = makeW( [ [ 1.0, 0.0 ] ] );
	const res = runCase( 'right', 'bad', H, 1, w, SELECT );
	assert.equal( res.info, -2, 'info' );
} );

test( 'zhsein: invalid initv returns info=-3', function t() {
	const m = new Int32Array( 1 );
	const SELECT = new Uint8Array( [ 1 ] );
	const H = makeMatrix( [ [ 1, 1, 1.0, 0.0 ] ] );
	const w = makeW( [ [ 1.0, 0.0 ] ] );
	const VL = new Complex128Array( LD * LD );
	const VR = new Complex128Array( LD * LD );
	const WORK = new Complex128Array( 1 );
	const RWORK = new Float64Array( 1 );
	const IFAILL = new Int32Array( LD );
	const IFAILR = new Int32Array( LD );
	m[ 0 ] = 0;
	const res = zhsein( 'right', 'no-source', 'bad', SELECT, 1, 0, 1, H, 1, LD, 0, w, 1, 0, VL, 1, LD, 0, VR, 1, LD, 0, LD, m, WORK, 1, 0, RWORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 ); // eslint-disable-line max-len
	assert.equal( res, -3, 'info' );
} );

test( 'zhsein: mm < m returns info=-13', function t() {
	const m = new Int32Array( 1 );
	const SELECT = new Uint8Array( [ 1, 1 ] );
	const H = makeMatrix( [ [ 1, 1, 1.0, 0.0 ], [ 2, 2, 2.0, 0.0 ] ] );
	const w = makeW( [ [ 1.0, 0.0 ], [ 2.0, 0.0 ] ] );
	const VL = new Complex128Array( LD * LD );
	const VR = new Complex128Array( LD * LD );
	const WORK = new Complex128Array( 4 );
	const RWORK = new Float64Array( 2 );
	const IFAILL = new Int32Array( LD );
	const IFAILR = new Int32Array( LD );
	m[ 0 ] = 0;
	const res = zhsein( 'right', 'no-source', 'no-init', SELECT, 1, 0, 2, H, 1, LD, 0, w, 1, 0, VL, 1, LD, 0, VR, 1, LD, 0, 1, m, WORK, 1, 0, RWORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 ); // eslint-disable-line max-len
	assert.equal( res, -13, 'info' );
} );

test( 'zhsein: left_converged_2x2 (IFAILL is -1 where the reference stores 0; entries past M and IFAILR untouched)', function t() {
	const tc = findCase( 'left_converged_2x2' );
	const H = makeMatrix( [ [ 1, 1, 1.0, 0.5 ], [ 1, 2, 1.0, 0.0 ], [ 2, 2, 2.0, -0.5 ] ] );
	const w = makeW( [ [ 1.0, 0.5 ], [ 2.0, -0.5 ] ] );
	const SELECT = new Uint8Array( [ 1, 1 ] );
	const m = new Int32Array( 1 );
	const VL = new Complex128Array( LD * LD );
	const VR = new Complex128Array( LD * LD );
	const WORK = new Complex128Array( 4 );
	const RWORK = new Float64Array( 2 );
	const IFAILL = new Int32Array( LD ).fill( 99 );
	const IFAILR = new Int32Array( LD ).fill( 99 );
	const info = zhsein( 'left', 'no-source', 'no-init', SELECT, 1, 0, 2, H, 1, LD, 0, w, 1, 0, VL, 1, LD, 0, VR, 1, LD, 0, LD, m, WORK, 1, 0, RWORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.equal( m[ 0 ], tc.m, 'm' );
	assert.deepEqual( toArray( IFAILL.slice( 0, tc.m ) ), expectedIfail( tc.ifaill.slice( 0, tc.m ) ), 'ifaill' );
	assert.deepEqual( toArray( IFAILL.slice( tc.m ) ), tc.ifaill.slice( tc.m ), 'ifaill past M (untouched)' );
	assert.deepEqual( toArray( IFAILR ), tc.ifailr, 'ifailr (not referenced)' );
});

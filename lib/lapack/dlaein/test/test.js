/* eslint-disable no-restricted-syntax */

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/


// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import { EXACT } from '../../../../test/harness/exact.js';
import dlaein from './../lib/base.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' ); // eslint-disable-line max-len
const lines = readFileSync( path.join( fixtureDir, 'dlaein.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
		return JSON.parse( line );
	} );


// CONSTANTS //

// Machine constants matching the Fortran test harness (DLAMCH with IEEE-754 double precision): // eslint-disable-line max-len
const UNFL = 2.2250738585072014e-308; // 'Safe minimum'
const ULP = 2.220446049250313e-16; // DLAMCH( 'Precision' ) = eps * base


// FUNCTIONS //

/**
* Returns a test case from the fixture data.
*
* @private
* @param {string} name - test case name
* @returns {*} result
*/
function findCase( name ) {
		return fixture.find( function find( t ) { return t.name === name;
	} );
}

/**
* Asserts that two arrays agree normwise: each error divided by the array's largest |expected|.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

/**
* Asserts that an output matches its Fortran fixture: bit for bit in the reference-exact mode, normwise otherwise.
*
* In the default mode dnrm2 keeps its own summation order (ticket 0133), so entries at rounding level differ
* from the reference.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - normwise tolerance (default mode)
* @param {string} msg - assertion message
*/
function assertFixture( actual, expected, tol, msg ) {
	if ( EXACT ) {
		assert.deepStrictEqual( Array.from( actual ), Array.from( expected ), msg );
		return;
	}
	assertArrayClose( actual, expected, tol, msg );
}

// Compute the infinity-norm of an upper Hessenberg matrix (like DLANHS('I', ...)). // eslint-disable-line max-len
/**
* DlanhsInf.
*
* @private
* @param {*} n - n
* @param {*} H - H
* @param {*} ldh - ldh
* @returns {*} result
*/
function dlanhsInf( n, H, ldh ) {
	let imax;
	let vmax = 0.0;
	let s, i, j;
	for ( i = 0; i < n; i++ ) {
		s = 0.0;
		imax = i - 1;
		if ( imax < 0 ) {
			imax = 0;
		}
		for ( j = imax; j < n; j++ ) {
			s += Math.abs( H[ ( i ) + ( j * ldh ) ] );
		}
		if ( s > vmax ) {
			vmax = s;
		}
	}
	return vmax;
}

// Build a column-major Float64Array of size ldh x n, filling from a row-major 2D array description. // eslint-disable-line max-len
/**
* BuildH.
*
* @private
* @param {*} data - data
* @param {*} ldh - ldh
* @param {*} n - n
* @returns {*} result
*/
function buildH( data, ldh, n ) {
	const H = new Float64Array( ldh * n );
	let i, j;
	for ( i = 0; i < n; i++ ) {
		for ( j = 0; j < n; j++ ) {
			H[ i + ( j * ldh ) ] = data[ i ][ j ];
		}
	}
	return H;
}

// Compute eps3, smlnum, bignum using the same formulas as DHSEIN.
/**
* MachineConsts.
*
* @private
* @param {*} n - n
* @param {*} hnorm - hnorm
* @returns {*} result
*/
function machineConsts( n, hnorm ) {
	const smlnum = UNFL * ( n / ULP );
	const bignum = ( 1.0 - ULP ) / smlnum;
	let eps3 = hnorm * ULP;
	if ( eps3 < smlnum ) {
		eps3 = smlnum;
	}
	return {
		'eps3': eps3,
		'smlnum': smlnum,
		'bignum': bignum
	};
}

// Run dlaein on (rightv, noinit, n, H, wr, wi, vrInit, viInit) and return { info, vr, vi }. // eslint-disable-line max-len
/**
* Run.
*
* @private
* @param {*} rightv - rightv
* @param {*} noinit - noinit
* @param {*} n - n
* @param {*} Hdata - Hdata
* @param {*} wr - wr
* @param {*} wi - wi
* @param {*} vrInit - vrInit
* @param {*} viInit - viInit
* @returns {*} result
*/
function run( rightv, noinit, n, Hdata, wr, wi, vrInit, viInit ) {
	const WORK = new Float64Array( n );
	const ldh = n;
	const ldb = n + 1;
	const VR = new Float64Array( n );
	const VI = new Float64Array( n );
	const H = buildH( Hdata, ldh, n );
	const B = new Float64Array( ldb * n );
	let i;

	if ( vrInit ) {
		for ( i = 0; i < n; i++ ) {
			VR[ i ] = vrInit[ i ];
		}
	}
	if ( viInit ) {
		for ( i = 0; i < n; i++ ) {
			VI[ i ] = viInit[ i ];
		}
	}

	const hnorm = dlanhsInf( n, H, ldh );
	const consts = machineConsts( n, hnorm );

	const info = dlaein(rightv, noinit, n, H, 1, ldh, 0, wr, wi, VR, 1, 0, VI, 1, 0, B, 1, ldb, 0, WORK, 1, 0, consts.eps3, consts.smlnum, consts.bignum); // eslint-disable-line max-len
	return {
		'info': info,
		'vr': VR,
		'vi': VI
	};
}


// DATA //

const H4 = [
	[ 4.0, 3.0, 2.0, 1.0 ],
	[ 1.0, 4.0, 3.0, 2.0 ],
	[ 0.0, 1.0, 4.0, 3.0 ],
	[ 0.0, 0.0, 1.0, 4.0 ]
];
const Hcpx4 = [
	[ 0.0, -1.0, 2.0, 1.0 ],
	[ 1.0, 0.0, 1.0, 2.0 ],
	[ 0.0, 1.0, 0.0, -1.0 ],
	[ 0.0, 0.0, 1.0, 0.0 ]
];
const Htri3 = [
	[ 1.0, 2.0, 3.0 ],
	[ 0.0, 4.0, 5.0 ],
	[ 0.0, 0.0, 6.0 ]
];
const Hcpx2 = [
	[ 0.0, -2.0 ],
	[ 1.0, 0.0 ]
];
const Hone = [ [ 3.5 ] ];
const Hmix5 = [
	[ 5.0, 4.0, 1.0, 0.5, 0.1 ],
	[ 1.0, 3.0, 2.0, 1.0, 0.5 ],
	[ 0.0, 2.0, 1.0, 3.0, 1.0 ],
	[ 0.0, 0.0, 1.5, 2.0, 2.0 ],
	[ 0.0, 0.0, 0.0, 0.5, 4.0 ]
];
const Hrc5 = [
	[ -0.1284, 1.2296, 1.6927, 1.648, -0.671 ],
	[ 1.6896, -1.5087, 0.754, 1.6333, -1.3897 ],
	[ 0.0, 0.0522, 0.575, -0.511, -0.8094 ],
	[ 0.0, 0.0, 0.3097, -0.6585, -0.2861 ],
	[ 0.0, 0.0, 0.0, 1.3487, -0.8205 ]
];
const Hlc5 = [
	[ -0.5042, -1.5265, 1.652, 1.6002, -0.9349 ],
	[ 1.5771, -0.043, 0.5477, -1.2475, -1.1089 ],
	[ 0.0, -1.9881, 1.6885, 1.8749, -1.1643 ],
	[ 0.0, 0.0, -1.916, 0.2611, 0.2576 ],
	[ 0.0, 0.0, 0.0, 0.7175, -1.7906 ]
];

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


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dlaein, 'function' );
});

test( 'dlaein: right_real_noinit_4x4', function t() {
	const tc = findCase( 'right_real_noinit_4x4' );
	const r = run( true, true, 4, H4, 4.0, 0.0, null, null );
	assert.equal( r.info, tc.info, 'info' );
	assertFixture( toArray( r.vr ), tc.vr, 1e-12, 'vr' );
});

test( 'dlaein: left_real_noinit_4x4', function t() {
	const tc = findCase( 'left_real_noinit_4x4' );
	const r = run( false, true, 4, H4, 4.0, 0.0, null, null );
	assert.equal( r.info, tc.info, 'info' );
	assertFixture( toArray( r.vr ), tc.vr, 1e-12, 'vr' );
});

test( 'dlaein: right_complex_noinit_4x4', function t() {
	const tc = findCase( 'right_complex_noinit_4x4' );
	const r = run( true, true, 4, Hcpx4, 0.0, 1.5, null, null );
	assert.equal( r.info, tc.info, 'info' );
	assertFixture( toArray( r.vr ), tc.vr, 1e-12, 'vr' );
	assertFixture( toArray( r.vi ), tc.vi, 1e-12, 'vi' );
});

test( 'dlaein: left_complex_noinit_4x4', function t() {
	const tc = findCase( 'left_complex_noinit_4x4' );
	const r = run( false, true, 4, Hcpx4, 0.0, 1.5, null, null );
	assert.equal( r.info, tc.info, 'info' );
	assertFixture( toArray( r.vr ), tc.vr, 1e-12, 'vr' );
	assertFixture( toArray( r.vi ), tc.vi, 1e-12, 'vi' );
});

test( 'dlaein: right_real_withinit_4x4', function t() {
	const tc = findCase( 'right_real_withinit_4x4' );
	const r = run( true, false, 4, H4, 4.0, 0.0, [ 1.0, 0.5, -0.5, -1.0 ], null );
	assert.equal( r.info, tc.info, 'info' );
	assertFixture( toArray( r.vr ), tc.vr, 1e-12, 'vr' );
});

test( 'dlaein: right_real_triangular_3x3', function t() {
	const tc = findCase( 'right_real_triangular_3x3' );
	const r = run( true, true, 3, Htri3, 4.0, 0.0, null, null );
	assert.equal( r.info, tc.info, 'info' );
	assertFixture( toArray( r.vr ), tc.vr, 1e-10, 'vr' );
});

test( 'dlaein: right_complex_2x2', function t() {
	const tc = findCase( 'right_complex_2x2' );
	const r = run( true, true, 2, Hcpx2, 0.0, 1.41421356, null, null );
	assert.equal( r.info, tc.info, 'info' );
	assertFixture( toArray( r.vr ), tc.vr, 1e-12, 'vr' );
	assertFixture( toArray( r.vi ), tc.vi, 1e-12, 'vi' );
});

test( 'dlaein: n1', function t() {
	const tc = findCase( 'n1' );
	const r = run( true, true, 1, Hone, 3.5, 0.0, null, null );
	assert.equal( r.info, tc.info, 'info' );
	assertFixture( toArray( r.vr ), tc.vr, 1e-12, 'vr' );
});

test( 'dlaein: left_real_withinit_4x4', function t() {
	const tc = findCase( 'left_real_withinit_4x4' );
	const r = run( false, false, 4, H4, 4.0, 0.0, [ 0.5, 1.0, 0.5, 0.25 ], null );
	assert.equal( r.info, tc.info, 'info' );
	assertFixture( toArray( r.vr ), tc.vr, 1e-12, 'vr' );
});

test( 'dlaein: right_complex_5x5', function t() {
	const tc = findCase( 'right_complex_5x5' );
	const r = run( true, true, 5, Hmix5, 2.5, 1.0, null, null );
	assert.equal( r.info, tc.info, 'info' );
	assertFixture( toArray( r.vr ), tc.vr, 1e-12, 'vr' );
	assertFixture( toArray( r.vi ), tc.vi, 1e-12, 'vi' );
});

// NOINIT keeps dnrm2 off the path, so these compare bit for bit in both modes. They exercise the complex elimination's `B = B - XR*B1 + XI*B2` update (evaluated left to right, ticket 0161).
test( 'dlaein: right_complex_rand_5x5 (exact)', function t() {
	const tc = findCase( 'right_complex_rand_5x5' );
	const r = run( true, true, 5, Hrc5, -0.4965786136036786, 0.3390948501339173, null, null ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info, 'info' );
	assert.deepStrictEqual( toArray( r.vr ), tc.vr, 'vr' );
	assert.deepStrictEqual( toArray( r.vi ), tc.vi, 'vi' );
});

test( 'dlaein: left_complex_rand_5x5 (exact)', function t() {
	const tc = findCase( 'left_complex_rand_5x5' );
	const r = run( false, true, 5, Hlc5, 1.183646115089009, 2.603267915108963, null, null ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info, 'info' );
	assert.deepStrictEqual( toArray( r.vr ), tc.vr, 'vr' );
	assert.deepStrictEqual( toArray( r.vi ), tc.vi, 'vi' );
});

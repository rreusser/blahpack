/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import dlartgp from './../lib/strided.js';


// VARIABLES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const fixtureRaw = readFileSync( path.join( fixtureDir, 'dlartgp.jsonl' ), 'utf8' );
const fixtureLines = fixtureRaw.replace( /\s+$/, '' ).split( '\n' );
const fixture = fixtureLines.map( parseLine );
const EPS = 2.220446049250313e-16;


// FUNCTIONS //

/**
* Parses a JSONL line.
*
* @private
* @param {string} line - JSONL line
* @returns {Object} parsed case
*/
function parseLine( line ) {
	return JSON.parse( line );
}

/**
* Locates a fixture case by name.
*
* @private
* @param {string} name - case name
* @returns {Object} fixture case
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < fixture.length; i += 1 ) {
		if ( fixture[ i ].name === name ) {
			return fixture[ i ];
		}
	}
	return null;
}

/**
* Returns the double whose IEEE 754 bit pattern is the given hex string.
*
* @private
* @param {string} hex - 16 hex digits
* @returns {number} value
*/
function fromHex( hex ) {
	const v = new DataView( new ArrayBuffer( 8 ) );
	v.setBigUint64( 0, BigInt( '0x' + hex ) );
	return v.getFloat64( 0 );
}

/**
* Returns the IEEE 754 bit pattern of a double as 16 hex digits.
*
* @private
* @param {number} x - value
* @returns {string} hex digits
*/
function toHex( x ) {
	const v = new DataView( new ArrayBuffer( 8 ) );
	v.setFloat64( 0, x );
	return v.getBigUint64( 0 ).toString( 16 ).toUpperCase().padStart( 16, '0' );
}

/**
* Runs dlartgp on the inputs of a bit-pattern fixture case (f, g, then cs, sn, r) and asserts every output matches gfortran bit for bit.
*
* @private
* @param {string} name - fixture case name
*/
function checkBitsCase( name ) {
	const labels = [ 'cs', 'sn', 'r' ];
	const tc = findCase( name );
	const x = tc.bits.map( fromHex );
	const out = new Float64Array( [ 12345.0, 12345.0, 12345.0 ] );
	let k;
	dlartgp( x[ 0 ], x[ 1 ], out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	for ( k = 0; k < 3; k += 1 ) {
		assert.ok( Object.is( out[ k ], x[ 2 + k ] ), name + ': ' + labels[ k ] + ': expected ' + tc.bits[ 2 + k ] + ', got ' + toHex( out[ k ] ) );
	}
}

/**
* Asserts that `actual` is approximately `expected` (relative tolerance).
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - relative tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts array closeness element-wise.
*
* @private
* @param {Float64Array} actual - actual array
* @param {Array} expected - expected array
* @param {number} tol - relative tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i += 1 ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Verifies Givens rotation identities and non-negativity of `r`.
*
* @private
* @param {number} f - first component
* @param {number} g - second component
* @param {Float64Array} out - output: `[cs, sn, r]`
* @param {number} tol - tolerance
*/
function verifyRotation( f, g, out, tol ) {

	const cs = out[ 0 ];
	const sn = out[ 1 ];
	const r = out[ 2 ];

	assert.ok( Math.abs( ( cs * cs ) + ( sn * sn ) - 1.0 ) < tol, 'cs^2 + sn^2 = 1' );
	assert.ok( r >= 0.0, 'r >= 0, got ' + r );

	const computedR = ( cs * f ) + ( sn * g );
	if ( r !== 0.0 ) {
		assert.ok( Math.abs( computedR - r ) / r < tol, 'cs*f + sn*g = r' );
	}
	const residual = ( -sn * f ) + ( cs * g );
	const scale = Math.max( Math.abs( f ), Math.abs( g ) );
	if ( scale > 0.0 ) {
		assert.ok( Math.abs( residual ) / scale < tol, '-sn*f + cs*g = 0' );
	}
}


// TESTS //

test( 'dlartgp.strided: basic (3,4)', function t() {
	const out = new Float64Array( 3 );
	const tc = findCase( 'basic' );
	dlartgp( 3.0, 4.0, out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	assertArrayClose( out, tc.out, 1e-14, 'out' );
	verifyRotation( 3.0, 4.0, out, 16.0 * EPS );
});

test( 'dlartgp.strided: g = 0', function t() {
	const out = new Float64Array( 3 );
	const tc = findCase( 'g_zero' );
	dlartgp( 2.5, 0.0, out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	assertArrayClose( out, tc.out, 1e-14, 'out' );
	assert.strictEqual( out[ 0 ], 1.0 );
	assert.strictEqual( out[ 1 ], 0.0 );
	assert.strictEqual( out[ 2 ], 2.5 );
});

test( 'dlartgp.strided: g = 0, negative f', function t() {
	const out = new Float64Array( 3 );
	const tc = findCase( 'g_zero_neg_f' );
	dlartgp( -2.5, 0.0, out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	assertArrayClose( out, tc.out, 1e-14, 'out' );
	assert.strictEqual( out[ 0 ], -1.0 );
	assert.strictEqual( out[ 1 ], 0.0 );
	assert.strictEqual( out[ 2 ], 2.5 );
});

test( 'dlartgp.strided: f = 0', function t() {
	const out = new Float64Array( 3 );
	const tc = findCase( 'f_zero' );
	dlartgp( 0.0, 7.0, out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	assertArrayClose( out, tc.out, 1e-14, 'out' );
	assert.strictEqual( out[ 0 ], 0.0 );
	assert.strictEqual( out[ 1 ], 1.0 );
	assert.strictEqual( out[ 2 ], 7.0 );
});

test( 'dlartgp.strided: f = 0, negative g', function t() {
	const out = new Float64Array( 3 );
	const tc = findCase( 'f_zero_neg_g' );
	dlartgp( 0.0, -7.0, out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	assertArrayClose( out, tc.out, 1e-14, 'out' );
	assert.strictEqual( out[ 0 ], 0.0 );
	assert.strictEqual( out[ 1 ], -1.0 );
	assert.strictEqual( out[ 2 ], 7.0 );
});

test( 'dlartgp.strided: both negative (r still >= 0)', function t() {
	const out = new Float64Array( 3 );
	const tc = findCase( 'neg_f_neg_g' );
	dlartgp( -3.0, -4.0, out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	assertArrayClose( out, tc.out, 1e-14, 'out' );
	assert.ok( out[ 2 ] >= 0.0 );
	verifyRotation( -3.0, -4.0, out, 16.0 * EPS );
});

test( 'dlartgp.strided: negative f, positive g', function t() {
	const out = new Float64Array( 3 );
	const tc = findCase( 'neg_f_pos_g' );
	dlartgp( -3.0, 4.0, out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	assertArrayClose( out, tc.out, 1e-14, 'out' );
	verifyRotation( -3.0, 4.0, out, 16.0 * EPS );
});

test( 'dlartgp.strided: large values (overflow-scale branch)', function t() {
	const out = new Float64Array( 3 );
	const tc = findCase( 'large' );
	const f = 1.0e200;
	const g = 2.0e200;
	dlartgp( f, g, out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	assertArrayClose( out, tc.out, 1e-14, 'out' );
	verifyRotation( f, g, out, 64.0 * EPS );
});

test( 'dlartgp.strided: small values (underflow-scale branch)', function t() {
	const out = new Float64Array( 3 );
	const tc = findCase( 'small' );
	const f = 1.0e-200;
	const g = 2.0e-200;
	dlartgp( f, g, out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	assertArrayClose( out, tc.out, 1e-14, 'out' );
	verifyRotation( f, g, out, 64.0 * EPS );
});

test( 'dlartgp.strided: mixed magnitudes', function t() {
	const out = new Float64Array( 3 );
	const tc = findCase( 'mixed' );
	const f = 1.0e-150;
	const g = 1.0e150;
	dlartgp( f, g, out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	assertArrayClose( out, tc.out, 1e-14, 'out' );
});

test( 'dlartgp.strided: equal f and g', function t() {
	const out = new Float64Array( 3 );
	const tc = findCase( 'equal' );
	dlartgp( 1.0, 1.0, out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	assertArrayClose( out, tc.out, 1e-14, 'out' );
	verifyRotation( 1.0, 1.0, out, 16.0 * EPS );
});

test( 'dlartgp.strided: f very small, g in normal range', function t() {
	const out = new Float64Array( 3 );
	const f = 1.0e-250;
	const g = 1.0;
	dlartgp( f, g, out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	verifyRotation( f, g, out, 64.0 * EPS );
	assert.ok( out[ 2 ] >= 0.0 );
});

test( 'dlartgp.strided: f very large, g in normal range', function t() {
	const out = new Float64Array( 3 );
	const f = 1.0e250;
	const g = 1.0;
	dlartgp( f, g, out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	verifyRotation( f, g, out, 64.0 * EPS );
	assert.ok( out[ 2 ] >= 0.0 );
});

test( 'dlartgp.strided: f = 1, g = 0 (identity)', function t() {
	const csOut = new Float64Array( 1 );
	const snOut = new Float64Array( 1 );
	const rOut = new Float64Array( 1 );
	dlartgp( 1.0, 0.0, csOut, snOut, rOut );
	assert.strictEqual( csOut[ 0 ], 1.0 );
	assert.strictEqual( snOut[ 0 ], 0.0 );
	assert.strictEqual( rOut[ 0 ], 1.0 );
});

test( 'dlartgp.strided: f = 0, g = 1', function t() {
	const csOut = new Float64Array( 1 );
	const snOut = new Float64Array( 1 );
	const rOut = new Float64Array( 1 );
	dlartgp( 0.0, 1.0, csOut, snOut, rOut );
	assert.strictEqual( csOut[ 0 ], 0.0 );
	assert.strictEqual( snOut[ 0 ], 1.0 );
	assert.strictEqual( rOut[ 0 ], 1.0 );
});

test( 'dlartgp.strided: assorted (5, 12)', function t() {
	const csOut = new Float64Array( 1 );
	const snOut = new Float64Array( 1 );
	const rOut = new Float64Array( 1 );
	dlartgp( 5.0, 12.0, csOut, snOut, rOut );
	assert.ok( Math.abs( rOut[ 0 ] - 13.0 ) < EPS * 13.0 );
	assert.ok( Math.abs( csOut[ 0 ] - ( 5.0 / 13.0 ) ) < EPS );
	assert.ok( Math.abs( snOut[ 0 ] - ( 12.0 / 13.0 ) ) < EPS );
});

test( 'dlartgp.strided: negative f very small (scaled branch, sign flip)', function t() {
	const out = new Float64Array( 3 );
	const f = -3.0e-200;
	const g = 4.0e-200;
	dlartgp( f, g, out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	assert.ok( out[ 2 ] >= 0.0 );
	verifyRotation( f, g, out, 64.0 * EPS );
});

test( 'dlartgp.strided: negative f very large (scaled branch, sign flip)', function t() {
	const out = new Float64Array( 3 );
	const f = -3.0e200;
	const g = 4.0e200;
	dlartgp( f, g, out.subarray( 0, 1 ), out.subarray( 1, 2 ), out.subarray( 2, 3 ) );
	assert.ok( out[ 2 ] >= 0.0 );
	verifyRotation( f, g, out, 64.0 * EPS );
});

test( 'dlartgp: max(|f|,|g|) in [2^484, 2^485) is rescaled by SAFMN2 = 2^-484 as in the reference (ticket 0089)', function t() {
	// Reference: EPS = DLAMCH('E') = 2^-53, so SAFMN2 = 2^INT(LOG2(SAFMIN/EPS)/2) = 2^-484 and SAFMX2 = 2^484. Here f ~ 1.12*2^484 >= SAFMX2, so the reference scales f and g by 2^-484 once; g*2^-484 is subnormal and rounds before SN = G1/R. With SAFMX2 = 2^485 (EPS = 2^-52) there is no scaling and SN rounds once to 3581*2^-1074 instead. Expected values are the output of the reference Fortran DLARTGP for these inputs (SN = 3580*2^-1074).
	const cs = new Float64Array( 1 );
	const sn = new Float64Array( 1 );
	const r = new Float64Array( 1 );
	dlartgp( 5.022053794935129e+145, 8.884465162142612e-175, cs, sn, r );
	assert.strictEqual( cs[ 0 ], 1.0 );
	assert.strictEqual( sn[ 0 ], 3580 * Math.pow( 2.0, -1074 ) );
	assert.strictEqual( sn[ 0 ], 1.769e-320 );
	assert.strictEqual( r[ 0 ], 5.022053794935129e+145 );
});

test( 'dlartgp.strided: g = 0, f = -0 gives cs = SIGN( 1, -0 ) = -1 (ticket 0153)', function t() {
	checkBitsCase( 'g_zero_neg_zero_f' );
});

test( 'dlartgp.strided: f = g = -0 gives cs = -1 (ticket 0153)', function t() {
	checkBitsCase( 'g_neg_zero_neg_zero_f' );
});

test( 'dlartgp.strided: f large, g = NaN: SCALE = MAX( |F1|, |G1| ) ignores the NaN, so the downscaling branch runs; all outputs NaN (ticket 0058)', function t() {
	checkBitsCase( 'nan_g_large_f' );
});

test( 'dlartgp.strided: f = NaN, g tiny: the upscaling loop runs on |G1| and ends; all outputs NaN (ticket 0058)', function t() {
	checkBitsCase( 'nan_f_tiny_g' );
});

test( 'dlartgp.strided: f tiny, g = NaN: the upscaling loop runs on |F1| and ends; all outputs NaN (ticket 0058)', function t() {
	checkBitsCase( 'nan_g_tiny_f' );
});

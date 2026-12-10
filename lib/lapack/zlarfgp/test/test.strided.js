/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-lines, max-lines-per-function */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlarfgp from './../lib/strided.js';
import wrapper from './../lib/zlarfgp.js';
import base from './../lib/base.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const fixtureRaw = readFileSync( path.join( fixtureDir, 'zlarfgp.jsonl' ), 'utf8' );
const fixtureLines = fixtureRaw.trim().split( '\n' );
const fixture = fixtureLines.map( parseLine );

/**
* Parse a JSONL line.
*
* @private
* @param {string} line - JSONL line
* @returns {Object} parsed object
*/
function parseLine( line ) {
	return JSON.parse( line );
}


// FUNCTIONS //

/**
* Locate a fixture case by name.
*
* @private
* @param {string} name - case name
* @returns {Object} fixture record
*/
function findCase( name ) {
	return fixture.find( matchName );

	/**
	* Match fixture record by name.
	*
	* @private
	* @param {Object} rec - fixture record
	* @returns {boolean} match
	*/
	function matchName( rec ) {
		return rec.name === name;
	}
}

/**
* Assert that two floats are close (relative tolerance).
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {string} msg - failure message
*/
function assertClose( actual, expected, msg ) {
	const relErr = Math.abs( actual - expected ) / Math.max( Math.abs( expected ), 1e-30 );
	assert.ok( relErr <= 1e-12, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Assert that two arrays are elementwise close.
*
* @private
* @param {Array} actual - actual values
* @param {Array} expected - expected values
* @param {string} label - failure label
*/
function assertArrayClose( actual, expected, label ) {
	let i;
	assert.strictEqual( actual.length, expected.length, label + ' length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], label + '[' + i + ']' );
	}
}

/**
* Convert a typed array to a plain Array.
*
* @private
* @param {TypedArray} arr - input array
* @returns {Array} plain array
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

test( 'zlarfgp: basic, n=3, positive real alpha', function t() {
	const alpha = new Complex128Array( [ 3.0, 0.0 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_basic_real_pos' );
	const x = new Complex128Array( [ 1.0, 0.0, 2.0, 0.0 ] );
	zlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfgp: basic, n=3, negative real alpha', function t() {
	const alpha = new Complex128Array( [ -3.0, 0.0 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_basic_real_neg' );
	const x = new Complex128Array( [ 1.0, 0.0, 2.0, 0.0 ] );
	zlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfgp: complex alpha and x', function t() {
	const alpha = new Complex128Array( [ 2.0, 1.0 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_complex' );
	const x = new Complex128Array( [ 1.0, -1.0, 0.5, 0.5 ] );
	zlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfgp: n=1, complex alpha', function t() {
	const alpha = new Complex128Array( [ 5.0, 3.0 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_n_one_complex' );
	const x = new Complex128Array( 0 );
	zlarfgp( 1, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
});

test( 'zlarfgp: n=1, negative real alpha', function t() {
	const alpha = new Complex128Array( [ -5.0, 0.0 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_n_one_neg_real' );
	const x = new Complex128Array( 0 );
	zlarfgp( 1, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
});

test( 'zlarfgp: n=1, positive real alpha', function t() {
	const alpha = new Complex128Array( [ 5.0, 0.0 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_n_one_pos_real' );
	const x = new Complex128Array( 0 );
	zlarfgp( 1, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
});

test( 'zlarfgp: n=0 (quick return)', function t() {
	const alpha = new Complex128Array( [ 5.0, 3.0 ] );
	const tau = new Complex128Array( 1 );
	zlarfgp( 0, alpha, 0, new Complex128Array( 0 ), 1, 0, tau, 0 );
	const tv = reinterpret( tau, 0 );
	assert.strictEqual( tv[ 0 ], 0.0 );
	assert.strictEqual( tv[ 1 ], 0.0 );
});

test( 'zlarfgp: x=0, positive real alpha => tau=0', function t() {
	const alpha = new Complex128Array( [ 4.0, 0.0 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_x_zero_alpha_real_pos' );
	const x = new Complex128Array( [ 0.0, 0.0, 0.0, 0.0 ] );
	zlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfgp: x=0, negative real alpha => tau=2', function t() {
	const alpha = new Complex128Array( [ -4.0, 0.0 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_x_zero_alpha_real_neg' );
	const x = new Complex128Array( [ 0.0, 0.0, 0.0, 0.0 ] );
	zlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfgp: x=0, complex alpha', function t() {
	const alpha = new Complex128Array( [ 4.0, 3.0 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_x_zero_alpha_complex' );
	const x = new Complex128Array( [ 0.0, 0.0, 0.0, 0.0 ] );
	zlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfgp: tiny nonzero x, complex alpha takes the general path (LAPACK 3.12.1)', function t() {
	const alpha = new Complex128Array( [ -4.0, 3.0 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_tiny_x_alpha_complex' );
	const x = new Complex128Array( [ 1.0e-20, 2.0e-20, -3.0e-20, 1.0e-20 ] );
	const xv = reinterpret( x, 0 );
	let i;
	zlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );

	// x is scaled by 1/(alpha+beta), not zeroed as under LAPACK 3.12.0. The
	// imaginary part of x[1] is exactly 0 in exact arithmetic (both results are
	// rounding noise), so compare against the scale of x:
	assert.notStrictEqual( xv[ 0 ], 0.0, 'x[0] is not zeroed' );
	for ( i = 0; i < tc.x.length; i++ ) {
		assert.ok( Math.abs( xv[ i ] - tc.x[ i ] ) <= 1e-12 * 3.4e-21, 'x[' + i + ']: expected ' + tc.x[ i ] + ', got ' + xv[ i ] ); // eslint-disable-line max-len
	}
});

test( 'zlarfgp: stride=2', function t() {
	const alpha = new Complex128Array( [ 2.0, -1.0 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_stride2' );
	const x = new Complex128Array( [ 1.0, 2.0, 99.0, 99.0, 3.0, 4.0, 99.0, 99.0 ] );
	zlarfgp( 3, alpha, 0, x, 2, 0, tau, 0 );
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfgp: larger case n=5', function t() {
	const alpha = new Complex128Array( [ 1.0, 1.0 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_larger' );
	const x = new Complex128Array( [ 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0 ] );
	zlarfgp( 5, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfgp: negative real alpha with real x, n=5', function t() {
	const alpha = new Complex128Array( [ -2.0, 0.0 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_neg_real_alpha_real_x' );
	const x = new Complex128Array( [ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0, 4.0, 0.0 ] );
	zlarfgp( 5, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfgp: rescaling loop triggered by very small values', function t() {
	const alpha = new Complex128Array( [ 1e-310, 0.0 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_rescaling' );
	const x = new Complex128Array( [ 1e-310, 0.0, 1e-310, 0.0 ] );
	zlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

/**
* Asserts the defining property of a complex elementary reflector: with `v = [1; x]` and `H = I - tau*v*v^H`, `H^H * u = [beta; 0]`, and `|beta| = norm(u)`.
*
* @private
* @param {Array} u - original `[alpha; x]` as interleaved real/imaginary parts
* @param {Array} v - reflector vector `[1; x]` as interleaved real/imaginary parts
* @param {Array} tauv - `tau` as `[re, im]`
* @param {number} beta - returned (real) `beta`
* @param {number} tol - absolute tolerance relative to `norm(u)`
*/
function assertReflector( u, v, tauv, beta, tol ) {
	let nrm;
	let sr;
	let si;
	let tr;
	let ti;
	let wr;
	let wi;
	let i;

	// s = v^H * u
	sr = 0.0;
	si = 0.0;
	nrm = 0.0;
	for ( i = 0; i < u.length; i += 2 ) {
		sr += ( v[ i ] * u[ i ] ) + ( v[ i + 1 ] * u[ i + 1 ] );
		si += ( v[ i ] * u[ i + 1 ] ) - ( v[ i + 1 ] * u[ i ] );
		nrm += ( u[ i ] * u[ i ] ) + ( u[ i + 1 ] * u[ i + 1 ] );
	}
	nrm = Math.sqrt( nrm );

	// t = conj(tau) * s
	tr = ( tauv[ 0 ] * sr ) + ( tauv[ 1 ] * si );
	ti = ( tauv[ 0 ] * si ) - ( tauv[ 1 ] * sr );
	for ( i = 0; i < u.length; i += 2 ) {
		wr = u[ i ] - ( ( v[ i ] * tr ) - ( v[ i + 1 ] * ti ) );
		wi = u[ i + 1 ] - ( ( v[ i ] * ti ) + ( v[ i + 1 ] * tr ) );
		assert.ok( Math.abs( wr - ( ( i === 0 ) ? beta : 0.0 ) ) <= tol * nrm, 'H^H*u re[' + ( i / 2 ) + ']: ' + wr ); // eslint-disable-line max-len
		assert.ok( Math.abs( wi ) <= tol * nrm, 'H^H*u im[' + ( i / 2 ) + ']: ' + wi ); // eslint-disable-line max-len
	}
	assert.ok( Math.abs( Math.abs( beta ) - nrm ) <= tol * nrm, '|beta| = norm(u)' ); // eslint-disable-line max-len
}

test( 'zlarfgp: base quick return for n=0 sets tau to zero', function t() {
	const alpha = new Complex128Array( [ 5.0, 3.0 ] );
	const tau = new Complex128Array( [ 7.0, -7.0 ] );
	const x = new Complex128Array( 0 );
	const out = base( 0, alpha, 0, x, 1, 0, tau, 0 );
	assert.strictEqual( out, x );
	assert.deepStrictEqual( toArray( reinterpret( tau, 0 ) ), [ 0.0, 0.0 ] );
	assert.deepStrictEqual( toArray( reinterpret( alpha, 0 ) ), [ 5.0, 3.0 ] );
});

test( 'zlarfgp: zero real part of alpha (sign of zero alpha)', function t() {
	const alpha = new Complex128Array( [ 0.0, 1.0 ] );
	const x = new Complex128Array( [ 1.0, 0.0, 2.0, 1.0 ] );
	const tau = new Complex128Array( 1 );
	let av;
	let xv;
	let tv;

	zlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );
	av = toArray( reinterpret( alpha, 0 ) );
	xv = toArray( reinterpret( x, 0 ) );
	tv = toArray( reinterpret( tau, 0 ) );

	// Reference ZLARFGP (LAPACK 3.12.0, gfortran) output; beta is non-negative:
	assertArrayClose( av, [ 2.64575131106459072, 0.0 ], 'alpha' );
	assertArrayClose( tv, [ 9.99999999999999778e-1, -3.77964473009227198e-1 ], 'tau' ); // eslint-disable-line max-len
	assertArrayClose( xv, [ -3.30718913883073840e-1, -1.25000000000000028e-1, -5.36437827766147679e-1, -5.80718913883073951e-1 ], 'x' ); // eslint-disable-line max-len
	assertReflector( [ 0.0, 1.0, 1.0, 0.0, 2.0, 1.0 ], [ 1.0, 0.0 ].concat( xv ), tv, av[ 0 ], 1e-14 ); // eslint-disable-line max-len
});

test( 'zlarfgp: alpha + beta overflows, real alpha (tiny-tau recovery, H = I)', function t() {
	const alpha = new Complex128Array( [ 1.5e308, 0.0 ] );
	const x = new Complex128Array( [ 1e300, 0.0, 1e299, 0.0 ] );
	const tau = new Complex128Array( 1 );

	zlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );

	// Reference ZLARFGP (LAPACK 3.12.0, gfortran): ALPHA+BETA overflows, so TAU underflows to zero and the routine falls back to H = I with BETA = |ALPHA| and X left unchanged:
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), [ 1.5e308, 0.0 ], 'alpha' ); // eslint-disable-line max-len
	assert.deepStrictEqual( toArray( reinterpret( tau, 0 ) ), [ 0.0, 0.0 ], 'tau' ); // eslint-disable-line max-len
	assert.deepStrictEqual( toArray( reinterpret( x, 0 ) ), [ 1e300, 0.0, 1e299, 0.0 ], 'x' ); // eslint-disable-line max-len
});

test( 'zlarfgp: alpha + beta overflows, complex alpha (tiny-tau recovery)', function t() {
	const alpha = new Complex128Array( [ 1.5e308, 1e-290 ] );
	const x = new Complex128Array( [ 1e300, 0.0, 1e299, 0.0 ] );
	const tau = new Complex128Array( 1 );
	let tv;

	zlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );

	// Reference ZLARFGP (LAPACK 3.12.0, gfortran): TAU = 1 - ALPHA/|ALPHA| (here zero to working precision), X zeroed, BETA = |ALPHA|:
	assertArrayClose( toArray( reinterpret( alpha, 0 ) ), [ 1.5e308, 0.0 ], 'alpha' ); // eslint-disable-line max-len
	tv = toArray( reinterpret( tau, 0 ) );
	assert.ok( tv[ 0 ] === 0.0, 'tau re' );
	assert.ok( tv[ 1 ] === 0.0, 'tau im' );
	assert.deepStrictEqual( toArray( reinterpret( x, 0 ) ), [ 0.0, 0.0, 0.0, 0.0 ], 'x' ); // eslint-disable-line max-len
});

test( 'zlarfgp: N = 0 sets tau to 0, as the reference does (both interfaces)', function t() {
	// ZLARFGP sets TAU = ZERO for N <= 0; strided.js and the wrapper used to
	// return first, leaving a stale tau (ticket 0094 PR).
	const alpha = new Complex128Array( [ 3.0, 1.0 ] );
	const x = new Complex128Array( 0 );
	let tau = new Complex128Array( [ 7.0, -2.0 ] );
	zlarfgp( 0, alpha, 0, x, 1, 0, tau, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( tau, 0 ) ), [ 0.0, 0.0 ], 'strided' );
	assert.deepStrictEqual( Array.from( reinterpret( alpha, 0 ) ), [ 3.0, 1.0 ], 'alpha unchanged' );
	tau = new Complex128Array( [ 7.0, -2.0 ] );
	wrapper( 0, alpha, x, 1, tau );
	assert.deepStrictEqual( Array.from( reinterpret( tau, 0 ) ), [ 0.0, 0.0 ], 'wrapper' );
});

test( 'zlarfgp: XNORM equal to EPS*|ALPHA| with real alpha takes the H = I shortcut (LE, not LT)', function t() {
	// ZLARFGP tests XNORM.LE.EPS*ABS(ALPHA): with alpha = 1 and x = [eps] the
	// two sides are equal, so H = I: TAU = 0 and alpha, x are untouched. TAU
	// starts nonzero so that both of its parts must be written:
	const eps = 2.220446049250313e-16; // dlamch( 'precision' ) = 2^-52
	const alpha = new Complex128Array( [ 1.0, 0.0 ] );
	const x = new Complex128Array( [ eps, 0.0 ] );
	const tau = new Complex128Array( [ 5.0, 7.0 ] );
	zlarfgp( 2, alpha, 0, x, 1, 0, tau, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( tau, 0 ) ), [ 0.0, 0.0 ], 'tau' );
	assert.deepStrictEqual( Array.from( reinterpret( alpha, 0 ) ), [ 1.0, 0.0 ], 'alpha' );
	assert.deepStrictEqual( Array.from( reinterpret( x, 0 ) ), [ eps, 0.0 ], 'x' );
});

test( 'zlarfgp: zero alpha and zero x gives H = I (ALPHR.GE.ZERO), TAU fully written', function t() {
	const alpha = new Complex128Array( [ 0.0, 0.0 ] );
	const x = new Complex128Array( [ 0.0, 0.0, 0.0, 0.0 ] );
	const tau = new Complex128Array( [ 5.0, 7.0 ] );
	zlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( tau, 0 ) ), [ 0.0, 0.0 ], 'tau' );
	assert.ok( Object.is( reinterpret( alpha, 0 )[ 0 ], 0.0 ), 'alpha re is +0' );
	assert.ok( Object.is( reinterpret( alpha, 0 )[ 1 ], 0.0 ), 'alpha im is +0' );
});

test( 'zlarfgp: x=0, negative real alpha: TAU = 2 exactly and ALPHA = -ALPHA (imag -0)', function t() {
	// ALPHA = -ALPHA negates both parts, so the zero imaginary part becomes -0:
	const alpha = new Complex128Array( [ -4.0, 0.0 ] );
	const x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	const tau = new Complex128Array( [ 5.0, 7.0 ] );
	zlarfgp( 1, alpha, 0, x, 1, 0, tau, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( tau, 0 ) ), [ 2.0, 0.0 ], 'tau' );
	assert.strictEqual( reinterpret( alpha, 0 )[ 0 ], 4.0, 'alpha re' );
	assert.ok( Object.is( reinterpret( alpha, 0 )[ 1 ], -0.0 ), 'alpha im is -0' );
	assert.deepStrictEqual( Array.from( reinterpret( x, 0 ) ), [ 1.0, 2.0, 3.0, 4.0 ], 'x untouched (N-1 = 0)' );
});


// COMPLEX MODULUS (ticket 0146) //

test( 'zlarfgp: ABS( TAU ) exactly at SMLNUM takes the reference\'s recovery branch (.LE.), bit for bit', function t() {
	const alpha = new Complex128Array( [ 1.0, 2.0 ** -969 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_tau_at_smlnum' );
	const x = new Complex128Array( [ 2.0 ** -530, 0.0 ] );
	zlarfgp( 2, alpha, 0, x, 1, 0, tau, 0 );
	assert.deepStrictEqual( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assert.deepStrictEqual( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assert.deepStrictEqual( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfgp: ALPHA = ZLADIV( ONE, ALPHA ) uses ZLADIV, not Smith\'s division (bit for bit)', function t() {
	// For this input ZLADIV and gfortran's `/` differ in the last bit of x:
	const alpha = new Complex128Array( [ 1.12, 1.38 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_zladiv' );
	const x = new Complex128Array( [ -1.65, 1.79 ] );
	zlarfgp( 2, alpha, 0, x, 1, 0, tau, 0 );
	assert.deepStrictEqual( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assert.deepStrictEqual( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assert.deepStrictEqual( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfgp: TAU = -ALPHA / BETA is -( ALPHA / BETA ), signed zeros included (bit for bit)', function t() {
	// ALPHA + BETA adds ( BETA, +0 ), so ( -4, -0 ) + ( -5, +0 ) = ( -9, +0 ) and TAU = -( ALPHA / BETA ) has imaginary part -0 (a componentwise sum keeps -0 and gives +0)
	const alpha = new Complex128Array( [ -4.0, -0.0 ] );
	const tau = new Complex128Array( 1 );
	const tc = findCase( 'zlarfgp_neg_tau_signed_zero' );
	const x = new Complex128Array( [ 3.0, 0.0 ] );
	zlarfgp( 2, alpha, 0, x, 1, 0, tau, 0 );
	assert.deepStrictEqual( toArray( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assert.deepStrictEqual( toArray( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assert.deepStrictEqual( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});


// FUNCTIONS (BIT PATTERNS) //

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
* Asserts that every value matches a fixture's hex bit patterns bit for bit (so signed zeros count).
*
* @private
* @param {Array} actual - actual values
* @param {Array<string>} bits - expected bit patterns
* @param {Array<string>} labels - value names
* @param {string} name - case name
*/
function assertBits( actual, bits, labels, name ) {
	let i;
	assert.strictEqual( actual.length, bits.length, name + ': length' );
	for ( i = 0; i < bits.length; i++ ) {
		assert.ok( Object.is( actual[ i ], fromHex( bits[ i ] ) ), name + ': ' + labels[ i ] + ': expected ' + fromHex( bits[ i ] ) + ' (' + bits[ i ] + '), got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}


// TESTS (SIGNED ZEROS) //

test( 'zlarfgp: real(alpha) = -0 with imag(alpha) nonzero takes the beta < 0 branch, as gfortran SIGN does (bit for bit)', function t() {
	// BETA = SIGN( DLAPY3( ALPHR, ALPHI, XNORM ), ALPHR ) is negative for ALPHR = -0, so TAU = -ALPHA / BETA (ticket 0153):
	const alpha = new Complex128Array( [ -0.0, 1.0 ] );
	const x = new Complex128Array( [ 3.0, 0.0, 4.0, 0.0 ] );
	const tau = new Complex128Array( 1 );
	zlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertBits( Array.from( reinterpret( alpha, 0 ) ).concat( Array.from( reinterpret( tau, 0 ) ), Array.from( reinterpret( x, 0 ) ) ), findCase( 'zlarfgp_alphr_neg_zero' ).bits, [ 'alphar', 'alphai', 'taur', 'taui', 'x1r', 'x1i', 'x2r', 'x2i' ], 'zlarfgp_alphr_neg_zero' ); // eslint-disable-line max-len
});

test( 'zlarfgp: real(alpha) = -0 with subnormal alpha and x recomputes beta after rescaling with its sign bit (bit for bit)', function t() {
	const alpha = new Complex128Array( [ -0.0, 1.0e-310 ] );
	const x = new Complex128Array( [ 3.0e-310, 0.0, 4.0e-310, 0.0 ] );
	const tau = new Complex128Array( 1 );
	zlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertBits( Array.from( reinterpret( alpha, 0 ) ).concat( Array.from( reinterpret( tau, 0 ) ), Array.from( reinterpret( x, 0 ) ) ), findCase( 'zlarfgp_alphr_neg_zero_rescaled' ).bits, [ 'alphar', 'alphai', 'taur', 'taui', 'x1r', 'x1i', 'x2r', 'x2i' ], 'zlarfgp_alphr_neg_zero_rescaled' ); // eslint-disable-line max-len
});

test( 'zlarfgp: scales exactly N-1 elements of x (the element after x is untouched)', () => {
	// x holds N-1 = 2 elements followed by a sentinel; the general path ends with x = alpha * x.
	const alpha = new Complex128Array( [ 1.0, 2.0 ] );
	const x = new Complex128Array( [ 3.0, -1.0, 0.5, 4.0, 7.0, -9.0 ] );
	const tau = new Complex128Array( 1 );
	zlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );
	const xv = reinterpret( x, 0 );
	assert.ok( xv[ 0 ] !== 3.0 || xv[ 1 ] !== -1.0, 'x was scaled' );
	assert.equal( xv[ 4 ], 7.0 );
	assert.equal( xv[ 5 ], -9.0 );
});

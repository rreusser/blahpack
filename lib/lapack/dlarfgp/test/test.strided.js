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
import assert from 'node:assert/strict';
import dlarfgp from './../lib/strided.js';


// FIXTURES //

import basic from './fixtures/basic.json' with { type: 'json' };
import alphaZero from './fixtures/alpha_zero.json' with { type: 'json' };
import nOne from './fixtures/n_one.json' with { type: 'json' };
import xZeroPos from './fixtures/x_zero_pos_alpha.json' with { type: 'json' };
import xZeroNeg from './fixtures/x_zero_neg_alpha.json' with { type: 'json' };
import negativeAlpha from './fixtures/negative_alpha.json' with { type: 'json' };
import nZero from './fixtures/n_zero.json' with { type: 'json' };
import stride2 from './fixtures/stride2.json' with { type: 'json' };
import largerN from './fixtures/larger_n.json' with { type: 'json' };
import alphaNegZeroSubnormalX from './fixtures/alpha_neg_zero_subnormal_x.json' with { type: 'json' };


// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
* @returns {void}
*/
function assertClose( actual, expected, tol, msg ) {

	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {Float64Array} actual - actual value
* @param {Array} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
* @returns {void}
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}


// TESTS //

test( 'dlarfgp is a function', function t() {
	assert.strictEqual( typeof dlarfgp, 'function' );
} );

test( 'dlarfgp: basic (positive alpha)', function t() {
	const alpha = new Float64Array( [ 3.0 ] );
	const tau = new Float64Array( 1 );
	const x = new Float64Array( [ 4.0, 0.0, 0.0 ] );

	dlarfgp( 4, alpha, 0, x, 1, 0, tau, 0 );

	assertClose( alpha[ 0 ], basic.alpha, 1e-14, 'alpha' );
	assertClose( tau[ 0 ], basic.tau, 1e-14, 'tau' );
	assertArrayClose( x, basic.x, 1e-14, 'x' );
	assert.ok( alpha[ 0 ] >= 0.0, 'beta must be non-negative' );
} );

test( 'dlarfgp: alpha = 0', function t() {
	const alpha = new Float64Array( [ 0.0 ] );
	const tau = new Float64Array( 1 );
	const x = new Float64Array( [ 3.0, 4.0 ] );

	dlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );

	assertClose( alpha[ 0 ], alphaZero.alpha, 1e-14, 'alpha' );
	assertClose( tau[ 0 ], alphaZero.tau, 1e-14, 'tau' );
	assertArrayClose( x, alphaZero.x, 1e-14, 'x' );
	assert.ok( alpha[ 0 ] >= 0.0, 'beta must be non-negative' );
} );

test( 'dlarfgp: n=1', function t() {
	const alpha = new Float64Array( [ 5.0 ] );
	const tau = new Float64Array( 1 );
	const x = new Float64Array( 1 );

	dlarfgp( 1, alpha, 0, x, 1, 0, tau, 0 );

	assertClose( alpha[ 0 ], nOne.alpha, 1e-14, 'alpha' );
	assertClose( tau[ 0 ], nOne.tau, 1e-14, 'tau' );
} );

test( 'dlarfgp: x all zero, positive alpha (tau=0)', function t() {
	const alpha = new Float64Array( [ 5.0 ] );
	const tau = new Float64Array( 1 );
	const x = new Float64Array( [ 0.0, 0.0 ] );

	dlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );

	assertClose( alpha[ 0 ], xZeroPos.alpha, 1e-14, 'alpha' );
	assertClose( tau[ 0 ], xZeroPos.tau, 1e-14, 'tau' );
} );

test( 'dlarfgp: x all zero, negative alpha (alpha flipped, tau=2)', function t() {
	const alpha = new Float64Array( [ -5.0 ] );
	const tau = new Float64Array( 1 );
	const x = new Float64Array( [ 0.0, 0.0 ] );

	dlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );

	assertClose( alpha[ 0 ], xZeroNeg.alpha, 1e-14, 'alpha' );
	assertClose( tau[ 0 ], xZeroNeg.tau, 1e-14, 'tau' );
	assert.ok( alpha[ 0 ] >= 0.0, 'beta must be non-negative' );
} );

test( 'dlarfgp: negative alpha (sign-flip branch)', function t() {
	const alpha = new Float64Array( [ -3.0 ] );
	const tau = new Float64Array( 1 );
	const x = new Float64Array( [ 4.0 ] );

	dlarfgp( 2, alpha, 0, x, 1, 0, tau, 0 );

	assertClose( alpha[ 0 ], negativeAlpha.alpha, 1e-14, 'alpha' );
	assertClose( tau[ 0 ], negativeAlpha.tau, 1e-14, 'tau' );
	assertArrayClose( x, negativeAlpha.x, 1e-14, 'x' );
	assert.ok( alpha[ 0 ] >= 0.0, 'beta must be non-negative' );
} );

test( 'dlarfgp: n=0 (tau=0, alpha unchanged)', function t() {
	const alpha = new Float64Array( [ 5.0 ] );
	const tau = new Float64Array( [ 99.0 ] );
	const x = new Float64Array( 1 );

	dlarfgp( 0, alpha, 0, x, 1, 0, tau, 0 );

	assertClose( alpha[ 0 ], nZero.alpha, 1e-14, 'alpha' );
	assertClose( tau[ 0 ], nZero.tau, 1e-14, 'tau' );
} );

test( 'dlarfgp: non-unit stride', function t() {
	const alpha = new Float64Array( [ 2.0 ] );
	const tau = new Float64Array( 1 );
	const x = new Float64Array( [ 1.0, 99.0, 2.0, 99.0, 2.0 ] );

	dlarfgp( 4, alpha, 0, x, 2, 0, tau, 0 );

	assertClose( alpha[ 0 ], stride2.alpha, 1e-14, 'alpha' );
	assertClose( tau[ 0 ], stride2.tau, 1e-14, 'tau' );
	assertArrayClose( x, stride2.x, 1e-14, 'x' );

	// Strided gaps must be untouched:
	assert.strictEqual( x[ 1 ], 99.0 );
	assert.strictEqual( x[ 3 ], 99.0 );
} );

test( 'dlarfgp: larger n', function t() {
	const alpha = new Float64Array( [ 1.5 ] );
	const tau = new Float64Array( 1 );
	const x = new Float64Array( [ 0.5, -0.25, 0.75, -0.125, 0.0625 ] );

	dlarfgp( 6, alpha, 0, x, 1, 0, tau, 0 );

	assertClose( alpha[ 0 ], largerN.alpha, 1e-14, 'alpha' );
	assertClose( tau[ 0 ], largerN.tau, 1e-14, 'tau' );
	assertArrayClose( x, largerN.x, 1e-14, 'x' );
	assert.ok( alpha[ 0 ] >= 0.0, 'beta must be non-negative' );
} );

test( 'dlarfgp: tiny inputs (smlnum rescaling branch)', function t() {
	const alpha = new Float64Array( [ 1e-300 ] );
	const tau = new Float64Array( 1 );
	const x = new Float64Array( [ 1e-300, 1e-300 ] );

	dlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );

	assert.ok( tau[ 0 ] >= 0.0 && tau[ 0 ] <= 2.0, 'tau in [0, 2]' );
	assert.ok( alpha[ 0 ] >= 0.0, 'beta must be non-negative' );
} );

test( 'dlarfgp: tiny negative alpha (smlnum rescaling branch)', function t() {
	const alpha = new Float64Array( [ -2e-300 ] );
	const tau = new Float64Array( 1 );
	const x = new Float64Array( [ 1e-300 ] );

	dlarfgp( 2, alpha, 0, x, 1, 0, tau, 0 );

	assert.ok( tau[ 0 ] >= 0.0 && tau[ 0 ] <= 2.0, 'tau in [0, 2]' );
	assert.ok( alpha[ 0 ] >= 0.0, 'beta must be non-negative' );
} );

test( 'dlarfgp: offsets into alpha and tau arrays', function t() {
	const alpha = new Float64Array( [ 99.0, 3.0, 99.0 ] );
	const tau = new Float64Array( [ 99.0, 0.0, 99.0 ] );
	const x = new Float64Array( [ 4.0, 0.0, 0.0 ] );

	dlarfgp( 4, alpha, 1, x, 1, 0, tau, 1 );

	assert.strictEqual( alpha[ 0 ], 99.0, 'alpha[0] untouched' );
	assert.strictEqual( alpha[ 2 ], 99.0, 'alpha[2] untouched' );
	assert.strictEqual( tau[ 0 ], 99.0, 'tau[0] untouched' );
	assert.strictEqual( tau[ 2 ], 99.0, 'tau[2] untouched' );
	assertClose( alpha[ 1 ], basic.alpha, 1e-14, 'alpha[1]' );
	assertClose( tau[ 1 ], basic.tau, 1e-14, 'tau[1]' );
} );

test( 'dlarfgp: offset into x array', function t() {
	const alpha = new Float64Array( [ 3.0 ] );
	const tau = new Float64Array( 1 );
	const x = new Float64Array( [ 99.0, 99.0, 4.0, 0.0, 0.0 ] );

	dlarfgp( 4, alpha, 0, x, 1, 2, tau, 0 );

	assert.strictEqual( x[ 0 ], 99.0, 'prefix untouched' );
	assert.strictEqual( x[ 1 ], 99.0, 'prefix untouched' );
	assertClose( alpha[ 0 ], basic.alpha, 1e-14, 'alpha' );
	assertClose( tau[ 0 ], basic.tau, 1e-14, 'tau' );
} );

test( 'dlarfgp: reflector property H*u = beta*e1 with beta >= 0', function t() {
	let dot, hi, i;

	const alpha = new Float64Array( [ -3.0 ] );
	const tau = new Float64Array( 1 );
	const x = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	const u = new Float64Array( [ -3.0, 1.0, 2.0, 3.0, 4.0 ] );

	dlarfgp( 5, alpha, 0, x, 1, 0, tau, 0 );

	const beta = alpha[ 0 ];
	assert.ok( beta >= 0.0, 'beta must be non-negative' );

	const v = new Float64Array( [ 1.0, x[ 0 ], x[ 1 ], x[ 2 ], x[ 3 ] ] );

	dot = 0.0;
	for ( i = 0; i < 5; i++ ) {
		dot += v[ i ] * u[ i ];
	}
	for ( i = 0; i < 5; i++ ) {
		hi = u[ i ] - ( tau[ 0 ] * v[ i ] * dot );
		if ( i === 0 ) {
			assertClose( hi, beta, 1e-13, 'H*u[0] = beta' );
		} else {
			assertClose( hi, 0.0, 1e-13, 'H*u[' + i + '] = 0' );
		}
	}
} );

test( 'dlarfgp: N<0 range error in wrapper', function t() {
	assert.throws( function thrw() {
		dlarfgp( -1, new Float64Array( 1 ), 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 0 ); // eslint-disable-line max-len
	}, RangeError );
} );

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

test( 'dlarfgp: alpha = -0 with subnormal x recomputes beta after rescaling with the sign bit of alpha (bit for bit)', function t() {
	// BETA = SIGN( DLAPY2( ALPHA, XNORM ), ALPHA ) is -XNORM for ALPHA = -0 (ticket 0153); the outputs equal those of the +XNORM path, but the recomputed BETA differs from the rescaled first one:
	const alpha = new Float64Array( [ -0.0 ] );
	const x = new Float64Array( [ 1.0e-310, 3.0e-310 ] );
	const tau = new Float64Array( 1 );
	dlarfgp( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertBits( [ alpha[ 0 ], tau[ 0 ], x[ 0 ], x[ 1 ] ], alphaNegZeroSubnormalX.bits, [ 'beta', 'tau', 'x1', 'x2' ], 'alpha_neg_zero_subnormal_x' ); // eslint-disable-line max-len
});

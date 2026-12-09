/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import assert from 'node:assert/strict';
import dlapy2 from './../lib/strided.js';

// FIXTURES //

import basic from './fixtures/basic.json' with { type: 'json' };
import x_zero from './fixtures/x_zero.json' with { type: 'json' };
import y_zero from './fixtures/y_zero.json' with { type: 'json' };
import both_zero from './fixtures/both_zero.json' with { type: 'json' };
import large from './fixtures/large.json' with { type: 'json' };
import negative from './fixtures/negative.json' with { type: 'json' };
import fractional from './fixtures/fractional.json' with { type: 'json' };
import fractional_x_larger from './fixtures/fractional_x_larger.json' with { type: 'json' };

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

test( 'dlapy2: basic 3,4 -> 5', function t() {
	const tc = basic;
	assertClose( dlapy2( 3.0, 4.0 ), tc.result, 1e-14, 'result' );
});

test( 'dlapy2: x=0', function t() {
	const tc = x_zero;
	assertClose( dlapy2( 0.0, 5.0 ), tc.result, 1e-14, 'result' );
});

test( 'dlapy2: y=0', function t() {
	const tc = y_zero;
	assertClose( dlapy2( 7.0, 0.0 ), tc.result, 1e-14, 'result' );
});

test( 'dlapy2: both zero', function t() {
	const tc = both_zero;
	assert.strictEqual( dlapy2( 0.0, 0.0 ), tc.result );
});

test( 'dlapy2: large values', function t() {
	const tc = large;
	assertClose( dlapy2( 1e+154, 1e+154 ), tc.result, 1e-14, 'result' );
});

test( 'dlapy2: negative values', function t() {
	const tc = negative;
	assertClose( dlapy2( -3.0, -4.0 ), tc.result, 1e-14, 'result' );
});

test( 'dlapy2: NaN propagation (x=NaN)', function t() {
	const result = dlapy2( NaN, 3.0 );
	assert.ok( Number.isNaN( result ), 'expected NaN' );
});

test( 'dlapy2: NaN propagation (y=NaN)', function t() {
	const result = dlapy2( 3.0, NaN );
	assert.ok( Number.isNaN( result ), 'expected NaN' );
});

test( 'dlapy2: non-integer values, |y| > |x|', function t() {
	const tc = fractional;
	assert.strictEqual( dlapy2( 0.3, -1.7 ), tc.result );
});

test( 'dlapy2: non-integer values, |x| > |y|', function t() {
	const tc = fractional_x_larger;
	assert.strictEqual( dlapy2( -2.25, 0.125 ), tc.result );
});

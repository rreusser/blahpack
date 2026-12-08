/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import dznrm2 from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';

// FIXTURES //

import single from './fixtures/single.json' with { type: 'json' };
import two_elements from './fixtures/two_elements.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import three_elements from './fixtures/three_elements.json' with { type: 'json' };
import stride_2 from './fixtures/stride_2.json' with { type: 'json' };
import large_values from './fixtures/large_values.json' with { type: 'json' };
import small_values from './fixtures/small_values.json' with { type: 'json' };
import large_and_medium from './fixtures/large_and_medium.json' with { type: 'json' };
import small_and_medium from './fixtures/small_and_medium.json' with { type: 'json' };
import small_dominant from './fixtures/small_dominant.json' with { type: 'json' };
import smallmedSingle from './fixtures/smallmed_single.json' with { type: 'json' };
import smallmedSmallDominant from './fixtures/smallmed_small_dominant.json' with { type: 'json' };
import smallmedMixed from './fixtures/smallmed_mixed.json' with { type: 'json' };
import smallmedNegStride from './fixtures/smallmed_neg_stride.json' with { type: 'json' };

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
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' ); // eslint-disable-line max-len
}

test( 'dznrm2: single complex element (3+4i) has norm 5', function t() {
	const tc = single;
	const zx = new Complex128Array( [ 3, 4 ] );
	assertClose( dznrm2( 1, zx, 1, 0 ), tc.result, 1e-14, 'single' );
});

test( 'dznrm2: two elements (1+0i), (0+1i) has norm sqrt(2)', function t() {
	const tc = two_elements;
	const zx = new Complex128Array( [ 1, 0, 0, 1 ] );
	assertClose( dznrm2( 2, zx, 1, 0 ), tc.result, 1e-14, 'two_elements' );
});

test( 'dznrm2: n=0 returns 0', function t() {
	const tc = n_zero;
	assert.equal( dznrm2( 0, new Complex128Array( 1 ), 1, 0 ), tc.result );
});

test( 'dznrm2: three elements', function t() {
	const tc = three_elements;
	const zx = new Complex128Array( [ 1, 2, 3, 4, 5, 6 ] );
	assertClose( dznrm2( 3, zx, 1, 0 ), tc.result, 1e-14, 'three_elements' );
});

test( 'dznrm2: stride=2', function t() {
	const tc = stride_2;

	// x(1) = (1,0), x(2) = (99,99), x(3) = (0,1) — stride 2 skips x(2)
	const zx = new Complex128Array( [ 1, 0, 99, 99, 0, 1 ] );
	assertClose( dznrm2( 2, zx, 2, 0 ), tc.result, 1e-14, 'stride_2' );
});

test( 'dznrm2: large values trigger overflow-safe (abig) path', function t() {
	const tc = large_values;
	const zx = new Complex128Array( [ 1e300, 1e300, 1e300, 1e300 ] );
	assertClose( dznrm2( 2, zx, 1, 0 ), tc.result, 1e-14, 'large_values' );
});

test( 'dznrm2: small values trigger underflow-safe (asml) path', function t() {
	const tc = small_values;
	const zx = new Complex128Array( [ 1e-300, 1e-300, 1e-300, 1e-300 ] );
	assertClose( dznrm2( 2, zx, 1, 0 ), tc.result, 1e-14, 'small_values' );
});

test( 'dznrm2: large and medium values (abig > 0, amed > 0)', function t() {
	const tc = large_and_medium;
	const zx = new Complex128Array( [ 1e300, 1e300, 1, 1 ] );
	assertClose( dznrm2( 2, zx, 1, 0 ), tc.result, 1e-14, 'large_and_medium' );
});

test( 'dznrm2: small and medium values (asml > 0, amed > 0, asml < amed)', function t() { // eslint-disable-line max-len
	const tc = small_and_medium;
	const zx = new Complex128Array( [ 1e-300, 1e-300, 1, 1 ] );
	assertClose( dznrm2( 2, zx, 1, 0 ), tc.result, 1e-14, 'small_and_medium' );
});

test( 'dznrm2: small dominant with medium (asml > amed branch)', function t() {
	const tc = small_dominant;

	// Many small complex values (just below TSML ~1.49e-154) plus one tiny medium value // eslint-disable-line max-len

	// (just above TSML). After scaling, small contribution dominates medium.
	const zx = new Complex128Array([
		1e-154,
		1e-154,  // small
		1e-154,
		1e-154,  // small
		1e-154,
		1e-154,  // small
		1e-154,
		1e-154,  // small
		1e-154,
		1e-154,  // small
		1e-154,
		1e-154,  // small
		1e-154,
		1e-154,  // small
		1e-154,
		1e-154,  // small
		1e-154,
		1e-154,  // small
		1.5e-154,
		0      // medium (just above TSML)
	]);
	assertClose( dznrm2( 10, zx, 1, 0 ), tc.result, 1e-14, 'small_dominant' );
});

test( 'dznrm2: comparable small and medium components combine as the reference does (ticket 0157)', function t() {
	const zx = new Complex128Array( [ 2e-155, 29e-155 ] );
	assertReference( [ dznrm2( 1, zx, 1, 0 ) ], smallmedSingle.result, 'smallmed_single' );
});

test( 'dznrm2: small-dominant combine of small and medium components matches the reference (ticket 0157)', function t() {
	const zx = new Complex128Array( [ 10e-155, 10e-155, 10e-155, 10e-155, 10e-155, 15e-155 ] );
	assertReference( [ dznrm2( 3, zx, 1, 0 ) ], smallmedSmallDominant.result, 'smallmed_small_dominant' );
});

test( 'dznrm2: several small and medium components combine as the reference does (ticket 0157)', function t() {
	const zx = new Complex128Array( [ 2e-155, 23e-155, 7e-155, 31e-155, 11e-155, 17e-155 ] );
	assertReference( [ dznrm2( 3, zx, 1, 0 ) ], smallmedMixed.result, 'smallmed_mixed' );
});

test( 'dznrm2: small and medium components with a negative stride match the reference (ticket 0157)', function t() {
	const zx = new Complex128Array( [ 11e-155, 17e-155, 99, 99, 7e-155, 31e-155, 99, 99, 2e-155, 23e-155 ] );
	assertReference( [ dznrm2( 3, zx, -2, 4 ) ], smallmedNegStride.result, 'smallmed_neg_stride' );
});

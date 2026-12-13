/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dpptrf from './../lib/strided.js';

// FIXTURES //

import upper_basic from './fixtures/upper_basic.json' with { type: 'json' };
import lower_basic from './fixtures/lower_basic.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one_upper from './fixtures/n_one_upper.json' with { type: 'json' };
import n_one_lower from './fixtures/n_one_lower.json' with { type: 'json' };
import not_spd_upper from './fixtures/not_spd_upper.json' with { type: 'json' };
import not_spd_lower from './fixtures/not_spd_lower.json' with { type: 'json' };
import identity_upper from './fixtures/identity_upper.json' with { type: 'json' };
import identity_lower from './fixtures/identity_lower.json' with { type: 'json' };
import upper_3x3 from './fixtures/upper_3x3.json' with { type: 'json' };
import lower_3x3 from './fixtures/lower_3x3.json' with { type: 'json' };
import not_spd_first_upper from './fixtures/not_spd_first_upper.json' with { type: 'json' };
import not_spd_first_lower from './fixtures/not_spd_first_lower.json' with { type: 'json' };
import upper_2x2 from './fixtures/upper_2x2.json' with { type: 'json' };
import lower_2x2 from './fixtures/lower_2x2.json' with { type: 'json' };

// FUNCTIONS //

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
	let relErr, i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i += 1 ) {
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / Math.max( Math.abs( expected[ i ] ), 1e-14 ); // eslint-disable-line max-len
		assert.ok( relErr <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

// TESTS //

test( 'dpptrf is a function', function t() {
	assert.equal( typeof dpptrf, 'function' );
});

test( 'dpptrf: upper_basic (N=4, uplo=upper)', function t() {

	const tc = upper_basic;
	const ap = new Float64Array( [ 4.0, 2.0, 5.0, 1.0, 1.0, 5.0, 0.5, 0.5, 1.0, 5.0 ] );
	const info = dpptrf( 'upper', 4, ap, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( ap, tc.ap, 1e-14, 'ap' );
});

test( 'dpptrf: lower_basic (N=4, uplo=lower)', function t() {

	const tc = lower_basic;
	const ap = new Float64Array( [ 4.0, 2.0, 1.0, 0.5, 5.0, 1.0, 0.5, 5.0, 1.0, 5.0 ] );
	const info = dpptrf( 'lower', 4, ap, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( ap, tc.ap, 1e-14, 'ap' );
});

test( 'dpptrf: n_zero (N=0, quick return)', function t() {

	const tc = n_zero;
	const ap = new Float64Array( [ 99.0 ] );
	const info = dpptrf( 'upper', 0, ap, 1, 0 );
	assert.equal( info, tc.info );
	assert.equal( ap[ 0 ], 99.0 );
});

test( 'dpptrf: n_one_upper (N=1, uplo=upper)', function t() {

	const tc = n_one_upper;
	const ap = new Float64Array( [ 9.0 ] );
	const info = dpptrf( 'upper', 1, ap, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( ap, tc.ap, 1e-14, 'ap' );
});

test( 'dpptrf: n_one_lower (N=1, uplo=lower)', function t() {

	const tc = n_one_lower;
	const ap = new Float64Array( [ 16.0 ] );
	const info = dpptrf( 'lower', 1, ap, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( ap, tc.ap, 1e-14, 'ap' );
});

test( 'dpptrf: not_spd_upper (info > 0, uplo=upper)', function t() {

	const tc = not_spd_upper;
	const ap = new Float64Array( [ 1.0, 2.0, 1.0 ] );
	const info = dpptrf( 'upper', 2, ap, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( ap, tc.ap, 1e-14, 'ap' );
});

test( 'dpptrf: not_spd_lower (info > 0, uplo=lower)', function t() {

	const tc = not_spd_lower;
	const ap = new Float64Array( [ 1.0, 2.0, 1.0 ] );
	const info = dpptrf( 'lower', 2, ap, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( ap, tc.ap, 1e-14, 'ap' );
});

test( 'dpptrf: identity_upper (N=3, identity matrix, uplo=upper)', function t() { // eslint-disable-line max-len

	const tc = identity_upper;
	const ap = new Float64Array( [ 1.0, 0.0, 1.0, 0.0, 0.0, 1.0 ] );
	const info = dpptrf( 'upper', 3, ap, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( ap, tc.ap, 1e-14, 'ap' );
});

test( 'dpptrf: identity_lower (N=3, identity matrix, uplo=lower)', function t() { // eslint-disable-line max-len

	const tc = identity_lower;
	const ap = new Float64Array( [ 1.0, 0.0, 0.0, 1.0, 0.0, 1.0 ] );
	const info = dpptrf( 'lower', 3, ap, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( ap, tc.ap, 1e-14, 'ap' );
});

test( 'dpptrf: upper_3x3 (N=3, uplo=upper)', function t() {

	const tc = upper_3x3;
	const ap = new Float64Array( [ 25.0, 5.0, 10.0, -5.0, 2.0, 6.0 ] );
	const info = dpptrf( 'upper', 3, ap, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( ap, tc.ap, 1e-14, 'ap' );
});

test( 'dpptrf: lower_3x3 (N=3, uplo=lower)', function t() {

	const tc = lower_3x3;
	const ap = new Float64Array( [ 25.0, 5.0, -5.0, 10.0, 2.0, 6.0 ] );
	const info = dpptrf( 'lower', 3, ap, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( ap, tc.ap, 1e-14, 'ap' );
});

test( 'dpptrf: not_spd_first_upper (info=1 at first diagonal, uplo=upper)', function t() { // eslint-disable-line max-len

	const tc = not_spd_first_upper;
	const ap = new Float64Array( [ -4.0, 1.0, 5.0 ] );
	const info = dpptrf( 'upper', 2, ap, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'dpptrf: not_spd_first_lower (info=1 at first diagonal, uplo=lower)', function t() { // eslint-disable-line max-len

	const tc = not_spd_first_lower;
	const ap = new Float64Array( [ 0.0, 1.0, 5.0 ] );
	const info = dpptrf( 'lower', 2, ap, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'dpptrf: upper_2x2 (N=2, uplo=upper)', function t() {

	const tc = upper_2x2;
	const ap = new Float64Array( [ 4.0, 2.0, 5.0 ] );
	const info = dpptrf( 'upper', 2, ap, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( ap, tc.ap, 1e-14, 'ap' );
});

test( 'dpptrf: lower_2x2 (N=2, uplo=lower)', function t() {

	const tc = lower_2x2;
	const ap = new Float64Array( [ 4.0, 2.0, 5.0 ] );
	const info = dpptrf( 'lower', 2, ap, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( ap, tc.ap, 1e-14, 'ap' );
});

test( 'dpptrf: supports non-unit stride (upper)', function t() {

	const ap = new Float64Array( [ 4.0, -1.0, 2.0, -1.0, 5.0 ] );
	const info = dpptrf( 'upper', 2, ap, 2, 0 );
	assert.equal( info, 0 );
	assert.equal( ap[ 0 ], 2.0 );
	assert.equal( ap[ 2 ], 1.0 );
	assert.equal( ap[ 4 ], 2.0 );
	assert.equal( ap[ 1 ], -1.0 );
	assert.equal( ap[ 3 ], -1.0 );
});

test( 'dpptrf: supports offset (lower)', function t() {

	const ap = new Float64Array( [ 0.0, 0.0, 0.0, 25.0 ] );
	const info = dpptrf( 'lower', 1, ap, 1, 3 );
	assert.equal( info, 0 );
	assert.equal( ap[ 3 ], 5.0 );
	assert.equal( ap[ 0 ], 0.0 );
});

test( 'dpptrf: supports non-unit stride (lower)', function t() {

	const ap = new Float64Array( [ 4.0, -1.0, 2.0, -1.0, 5.0 ] );
	const info = dpptrf( 'lower', 2, ap, 2, 0 );
	assert.equal( info, 0 );
	assert.equal( ap[ 0 ], 2.0 );
	assert.equal( ap[ 2 ], 1.0 );
	assert.equal( ap[ 4 ], 2.0 );
	assert.equal( ap[ 1 ], -1.0 );
	assert.equal( ap[ 3 ], -1.0 );
});

/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhpr2 from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';

// FIXTURES //

import upper_basic from './fixtures/upper_basic.json' with { type: 'json' };
import lower_basic from './fixtures/lower_basic.json' with { type: 'json' };
import complex_alpha from './fixtures/complex_alpha.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import scalar from './fixtures/scalar.json' with { type: 'json' };
import stride_2 from './fixtures/stride_2.json' with { type: 'json' };
import zero_elements from './fixtures/zero_elements.json' with { type: 'json' };
import lower_stride_2 from './fixtures/lower_stride_2.json' with { type: 'json' };
import zeroSkipUpperInf from './fixtures/zero_skip_upper_inf.json' with { type: 'json' };
import zeroSkipUpperNan from './fixtures/zero_skip_upper_nan.json' with { type: 'json' };
import zeroSkipUpperSignedZero from './fixtures/zero_skip_upper_signed_zero.json' with { type: 'json' };
import zeroSkipLowerInf from './fixtures/zero_skip_lower_inf.json' with { type: 'json' };
import zeroSkipLowerNan from './fixtures/zero_skip_lower_nan.json' with { type: 'json' };
import zeroSkipLowerSignedZero from './fixtures/zero_skip_lower_signed_zero.json' with { type: 'json' };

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
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ); // eslint-disable-line max-len
		assert.ok( relErr <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

// TESTS //

test( 'zhpr2 is a function', function t() {
	assert.strictEqual( typeof zhpr2, 'function' );
});

test( 'zhpr2: upper triangle, N=3, alpha=(1,0)', function t() {

	const tc = upper_basic;
	const ap = new Complex128Array( [ 2.0, 0.0, 1.0, 1.0, 4.0, 0.0, 3.0, -2.0, 2.0, 1.0, 5.0, 0.0 ] ); // eslint-disable-line max-len
	const x = new Complex128Array( [ 1.0, 0.5, 2.0, -1.0, 3.0, 1.0 ] );
	const y = new Complex128Array( [ 0.5, 1.0, 1.5, -0.5, 2.5, 0.0 ] );
	const alpha = new Complex128( 1.0, 0.0 );
	zhpr2( 'upper', 3, alpha, x, 1, 0, y, 1, 0, ap, 1, 0 );
	const rv = reinterpret( ap, 0 );
	assertArrayClose( rv, tc.AP, 1e-14, 'AP' );
});

test( 'zhpr2: lower triangle, N=3, alpha=(1,0)', function t() {

	const tc = lower_basic;
	const ap = new Complex128Array( [ 2.0, 0.0, 1.0, -1.0, 3.0, 2.0, 4.0, 0.0, 2.0, -1.0, 5.0, 0.0 ] ); // eslint-disable-line max-len
	const x = new Complex128Array( [ 1.0, 0.5, 2.0, -1.0, 3.0, 1.0 ] );
	const y = new Complex128Array( [ 0.5, 1.0, 1.5, -0.5, 2.5, 0.0 ] );
	const alpha = new Complex128( 1.0, 0.0 );
	zhpr2( 'lower', 3, alpha, x, 1, 0, y, 1, 0, ap, 1, 0 );
	const rv = reinterpret( ap, 0 );
	assertArrayClose( rv, tc.AP, 1e-14, 'AP' );
});

test( 'zhpr2: complex alpha=(2,1)', function t() {

	const tc = complex_alpha;
	const ap = new Complex128Array( [ 2.0, 0.0, 1.0, 1.0, 4.0, 0.0, 3.0, -2.0, 2.0, 1.0, 5.0, 0.0 ] ); // eslint-disable-line max-len
	const x = new Complex128Array( [ 1.0, 0.5, 2.0, -1.0, 3.0, 1.0 ] );
	const y = new Complex128Array( [ 0.5, 1.0, 1.5, -0.5, 2.5, 0.0 ] );
	const alpha = new Complex128( 2.0, 1.0 );
	zhpr2( 'upper', 3, alpha, x, 1, 0, y, 1, 0, ap, 1, 0 );
	const rv = reinterpret( ap, 0 );
	assertArrayClose( rv, tc.AP, 1e-14, 'AP' );
});

test( 'zhpr2: alpha=0 is a no-op', function t() {

	const expected = [ 2.0, 0.0, 1.0, 1.0, 4.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ];
	const ap = new Complex128Array( [ 2.0, 0.0, 1.0, 1.0, 4.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ] ); // eslint-disable-line max-len
	const x = new Complex128Array( [ 1.0, 0.5, 2.0, -1.0, 3.0, 1.0 ] );
	const y = new Complex128Array( [ 0.5, 1.0, 1.5, -0.5, 2.5, 0.0 ] );
	const alpha = new Complex128( 0.0, 0.0 );
	zhpr2( 'upper', 3, alpha, x, 1, 0, y, 1, 0, ap, 1, 0 );
	const rv = reinterpret( ap, 0 );
	assertArrayClose( rv, expected, 1e-14, 'AP' );
});

test( 'zhpr2: N=0 quick return', function t() {

	const tc = n_zero;
	const ap = new Complex128Array( [ 99.0, 0.0 ] );
	const x = new Complex128Array( [ 1.0, 0.5 ] );
	const y = new Complex128Array( [ 0.5, 1.0 ] );
	const alpha = new Complex128( 1.0, 0.0 );
	zhpr2( 'upper', 0, alpha, x, 1, 0, y, 1, 0, ap, 1, 0 );
	const rv = reinterpret( ap, 0 );
	assertArrayClose( rv, tc.AP, 1e-14, 'AP' );
});

test( 'zhpr2: N=1 scalar case', function t() {

	const tc = scalar;
	const ap = new Complex128Array( [ 3.0, 0.0 ] );
	const x = new Complex128Array( [ 2.0, 1.0 ] );
	const y = new Complex128Array( [ 1.0, -0.5 ] );
	const alpha = new Complex128( 1.0, 0.5 );
	zhpr2( 'upper', 1, alpha, x, 1, 0, y, 1, 0, ap, 1, 0 );
	const rv = reinterpret( ap, 0 );
	assertArrayClose( rv, tc.AP, 1e-14, 'AP' );
});

test( 'zhpr2: non-unit stride (incx=2, incy=2)', function t() {

	const tc = stride_2;
	const ap = new Complex128Array( [ 2.0, 0.0, 1.0, 1.0, 4.0, 0.0, 3.0, -2.0, 2.0, 1.0, 5.0, 0.0 ] ); // eslint-disable-line max-len
	const x = new Complex128Array( [ 1.0, 0.5, 0.0, 0.0, 2.0, -1.0, 0.0, 0.0, 3.0, 1.0 ] ); // eslint-disable-line max-len
	const y = new Complex128Array( [ 0.5, 1.0, 0.0, 0.0, 1.5, -0.5, 0.0, 0.0, 2.5, 0.0 ] ); // eslint-disable-line max-len
	const alpha = new Complex128( 1.0, 0.0 );
	zhpr2( 'upper', 3, alpha, x, 2, 0, y, 2, 0, ap, 1, 0 );
	const rv = reinterpret( ap, 0 );
	assertArrayClose( rv, tc.AP, 1e-14, 'AP' );
});

test( 'zhpr2: zero elements in x and y', function t() {

	const tc = zero_elements;
	const ap = new Complex128Array( [ 2.0, 0.0, 1.0, 1.0, 4.0, 0.0, 3.0, -2.0, 2.0, 1.0, 5.0, 0.0 ] ); // eslint-disable-line max-len
	const x = new Complex128Array( [ 1.0, 0.5, 0.0, 0.0, 3.0, 1.0 ] );
	const y = new Complex128Array( [ 0.5, 1.0, 0.0, 0.0, 2.5, 0.0 ] );
	const alpha = new Complex128( 1.0, 0.0 );
	zhpr2( 'upper', 3, alpha, x, 1, 0, y, 1, 0, ap, 1, 0 );
	const rv = reinterpret( ap, 0 );
	assertArrayClose( rv, tc.AP, 1e-14, 'AP' );
});

test( 'zhpr2: lower triangle with zero elements in x and y', function t() {

	const ap = new Complex128Array( [ 2.0, 0.5, 1.0, -1.0, 3.0, 2.0, 4.0, 0.3, 2.0, -1.0, 5.0, 0.1 ] ); // eslint-disable-line max-len
	const x = new Complex128Array( [ 1.0, 0.5, 0.0, 0.0, 3.0, 1.0 ] );
	const y = new Complex128Array( [ 0.5, 1.0, 0.0, 0.0, 2.5, 0.0 ] );
	const alpha = new Complex128( 1.0, 0.0 );
	zhpr2( 'lower', 3, alpha, x, 1, 0, y, 1, 0, ap, 1, 0 );
	const rv = reinterpret( ap, 0 );
	assert.ok( Math.abs( rv[0] - 4.0 ) < 1e-14, 'ap[0,0] real' );
	assert.ok( Math.abs( rv[1] - 0.0 ) < 1e-14, 'ap[0,0] imag' );
	assert.ok( Math.abs( rv[7] - 0.0 ) < 1e-14, 'ap[1,1] imag forced to 0' );
	assert.ok( Math.abs( rv[11] - 0.0 ) < 1e-14, 'ap[2,2] imag' );
});

test( 'zhpr2: lower triangle with non-unit stride', function t() {

	const tc = lower_stride_2;
	const ap = new Complex128Array( [ 2.0, 0.0, 1.0, -1.0, 3.0, 2.0, 4.0, 0.0, 2.0, -1.0, 5.0, 0.0 ] ); // eslint-disable-line max-len
	const x = new Complex128Array( [ 1.0, 0.5, 0.0, 0.0, 2.0, -1.0, 0.0, 0.0, 3.0, 1.0 ] ); // eslint-disable-line max-len
	const y = new Complex128Array( [ 0.5, 1.0, 0.0, 0.0, 1.5, -0.5, 0.0, 0.0, 2.5, 0.0 ] ); // eslint-disable-line max-len
	const alpha = new Complex128( 1.0, 0.0 );
	zhpr2( 'lower', 3, alpha, x, 2, 0, y, 2, 0, ap, 1, 0 );
	const rv = reinterpret( ap, 0 );
	assertArrayClose( rv, tc.AP, 1e-14, 'AP' );
});

// ZERO-SKIP CASES (ticket 0156) //

/**
* Returns the inputs of a zero-skip case (as in `test/fortran/test_zhpr2.f90`, `zs_zhpr2`).
*
* @private
* @param {string} kind - `inf`, `nan` or `signed_zero`
* @returns {Object} `A` (interleaved doubles), `x`, `y`
*/
function zeroSkipInputs( kind ) {
	const Av = new Float64Array( 42 );
	const x = new Float64Array( [ 1, 1, 0, 0, 3, -1, 0, 0, 0, 0, 6, 0.5 ] );
	const y = new Float64Array( [ 2, 0, 0, 0, -1, 1, 1, 0, 0, 0, 5, -1 ] );
	let k;
	for ( k = 0; k < 21; k++ ) {
		Av[ 2 * k ] = 0.5 * ( k + 1 );
		Av[ ( 2 * k ) + 1 ] = 0.25 * ( k + 1 );
	}
	if ( kind === 'inf' ) {
		x[ 4 ] = Infinity;
	} else if ( kind === 'nan' ) {
		y[ 4 ] = NaN;
	} else {
		Av.fill( -0.0 );
		x[ 8 ] = -0.0;
		y[ 3 ] = -0.0;
	}
	return { 'A': Av, 'x': new Complex128Array( x ), 'y': new Complex128Array( y ) };
}

test( 'zhpr2: x(j) = y(j) = 0 skips column j as in the reference (upper): inf (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'inf' );
	A = new Complex128Array( v.A );
	zhpr2( 'upper', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipUpperInf.A, 'AP' );
});

test( 'zhpr2: x(j) = y(j) = 0 skips column j as in the reference (upper): nan (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'nan' );
	A = new Complex128Array( v.A );
	zhpr2( 'upper', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipUpperNan.A, 'AP' );
});

test( 'zhpr2: x(j) = y(j) = 0 skips column j as in the reference (upper): signed_zero (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'signed_zero' );
	A = new Complex128Array( v.A );
	zhpr2( 'upper', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipUpperSignedZero.A, 'AP' );
});

test( 'zhpr2: x(j) = y(j) = 0 skips column j as in the reference (lower): inf (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'inf' );
	A = new Complex128Array( v.A );
	zhpr2( 'lower', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipLowerInf.A, 'AP' );
});

test( 'zhpr2: x(j) = y(j) = 0 skips column j as in the reference (lower): nan (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'nan' );
	A = new Complex128Array( v.A );
	zhpr2( 'lower', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipLowerNan.A, 'AP' );
});

test( 'zhpr2: x(j) = y(j) = 0 skips column j as in the reference (lower): signed_zero (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'signed_zero' );
	A = new Complex128Array( v.A );
	zhpr2( 'lower', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipLowerSignedZero.A, 'AP' );
});

/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zher2 from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';
const strided = zher2;

// FIXTURES //

import upper_basic from './fixtures/upper_basic.json' with { type: 'json' };
import lower_basic from './fixtures/lower_basic.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import upper_stride from './fixtures/upper_stride.json' with { type: 'json' };
import lower_stride from './fixtures/lower_stride.json' with { type: 'json' };
import complex_alpha from './fixtures/complex_alpha.json' with { type: 'json' };
import upper_3x3 from './fixtures/upper_3x3.json' with { type: 'json' };
import upper_zeros from './fixtures/upper_zeros.json' with { type: 'json' };
import zeroSkipUpperInf from './fixtures/zero_skip_upper_inf.json' with { type: 'json' };
import zeroSkipUpperNan from './fixtures/zero_skip_upper_nan.json' with { type: 'json' };
import zeroSkipUpperSignedZero from './fixtures/zero_skip_upper_signed_zero.json' with { type: 'json' };
import zeroSkipPartsUpper from './fixtures/zero_skip_parts_upper.json' with { type: 'json' };
import zeroSkipPartsLower from './fixtures/zero_skip_parts_lower.json' with { type: 'json' };
import zeroSkipLowerInf from './fixtures/zero_skip_lower_inf.json' with { type: 'json' };
import zeroSkipLowerNan from './fixtures/zero_skip_lower_nan.json' with { type: 'json' };
import zeroSkipLowerSignedZero from './fixtures/zero_skip_lower_signed_zero.json' with { type: 'json' };

// FUNCTIONS //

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
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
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

// TESTS //

test( 'zher2: upper_basic (UPLO=U, N=2, alpha=(1,0))', function t() {

	const tc = upper_basic;
	const A = new Complex128Array([
		2,
		0,
		0,
		0,
		1,
		1,
		3,
		0
	]);
	const x = new Complex128Array( [ 1, 0, 0, 1 ] );
	const y = new Complex128Array( [ 1, 1, 2, 0 ] );
	const alpha = new Complex128( 1, 0 );
	const result = zher2( 'upper', 2, alpha, x, 1, 0, y, 1, 0, A, 1, 2, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher2: lower_basic (UPLO=L, N=2, alpha=(1,0))', function t() {

	const tc = lower_basic;
	const A = new Complex128Array([
		2,
		0,
		1,
		-1,
		0,
		0,
		3,
		0
	]);
	const x = new Complex128Array( [ 1, 0, 0, 1 ] );
	const y = new Complex128Array( [ 1, 1, 2, 0 ] );
	const alpha = new Complex128( 1, 0 );
	const result = zher2( 'lower', 2, alpha, x, 1, 0, y, 1, 0, A, 1, 2, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher2: n_zero (N=0 quick return)', function t() {

	const tc = n_zero;
	const A = new Complex128Array( [ 99, 88 ] );
	const x = new Complex128Array( 0 );
	const y = new Complex128Array( 0 );
	const alpha = new Complex128( 1, 0 );
	const result = zher2( 'upper', 0, alpha, x, 1, 0, y, 1, 0, A, 1, 1, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher2: alpha_zero (alpha=0 quick return)', function t() {

	const tc = alpha_zero;
	const A = new Complex128Array( [ 99, 88, 0, 0, 0, 0, 0, 0 ] );
	const x = new Complex128Array( [ 1, 0, 0, 1 ] );
	const y = new Complex128Array( [ 1, 1, 2, 0 ] );
	const alpha = new Complex128( 0, 0 );
	const result = zher2( 'upper', 2, alpha, x, 1, 0, y, 1, 0, A, 1, 2, 0 );
	assert.strictEqual( result, A );
	const Av = toArray( reinterpret( A, 0 ) );
	assertArrayClose( Av.slice( 0, 2 ), tc.A, 1e-14, 'A' );
	assert.deepStrictEqual( Av.slice( 2 ), [ 0, 0, 0, 0, 0, 0 ] );
});

test( 'zher2: n_one (N=1)', function t() {

	const tc = n_one;
	const A = new Complex128Array( [ 5, 0 ] );
	const x = new Complex128Array( [ 2, 3 ] );
	const y = new Complex128Array( [ 1, -1 ] );
	const alpha = new Complex128( 1, 0 );
	const result = zher2( 'upper', 1, alpha, x, 1, 0, y, 1, 0, A, 1, 1, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher2: upper_stride (UPLO=U, incx=2, incy=2)', function t() {

	const tc = upper_stride;
	const A = new Complex128Array([
		2,
		0,
		0,
		0,
		0,
		0,
		1,
		1,
		3,
		0,
		0,
		0,
		2,
		-1,
		1,
		2,
		4,
		0
	]);
	const x = new Complex128Array( [ 1, 0, 0, 0, 0, 1, 0, 0, 1, 1 ] );
	const y = new Complex128Array( [ 1, 1, 0, 0, 2, 0, 0, 0, 0, -1 ] );
	const alpha = new Complex128( 1, 0 );
	const result = zher2( 'upper', 3, alpha, x, 2, 0, y, 2, 0, A, 1, 3, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher2: lower_stride (UPLO=L, incx=2, incy=2)', function t() {

	const tc = lower_stride;
	const A = new Complex128Array([
		2,
		0,
		1,
		-1,
		2,
		1,
		0,
		0,
		3,
		0,
		1,
		-2,
		0,
		0,
		0,
		0,
		4,
		0
	]);
	const x = new Complex128Array( [ 1, 0, 0, 0, 0, 1, 0, 0, 1, 1 ] );
	const y = new Complex128Array( [ 1, 1, 0, 0, 2, 0, 0, 0, 0, -1 ] );
	const alpha = new Complex128( 1, 0 );
	const result = zher2( 'lower', 3, alpha, x, 2, 0, y, 2, 0, A, 1, 3, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher2: complex_alpha (alpha=(2,1))', function t() {

	const tc = complex_alpha;
	const A = new Complex128Array([
		1,
		0,
		0,
		0,
		0,
		1,
		2,
		0
	]);
	const x = new Complex128Array( [ 1, 0, 1, 0 ] );
	const y = new Complex128Array( [ 1, 0, 0, 1 ] );
	const alpha = new Complex128( 2, 1 );
	const result = zher2( 'upper', 2, alpha, x, 1, 0, y, 1, 0, A, 1, 2, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher2: upper_3x3 (UPLO=U, N=3, larger matrix)', function t() {

	const tc = upper_3x3;
	const A = new Complex128Array([
		1,
		0,
		0,
		0,
		0,
		0,
		2,
		1,
		3,
		0,
		0,
		0,
		0,
		-1,
		1,
		1,
		5,
		0
	]);
	const x = new Complex128Array( [ 1, 1, 2, 0, 0, 3 ] );
	const y = new Complex128Array( [ 0, 1, 1, -1, 2, 2 ] );
	const alpha = new Complex128( 1, 0 );
	const result = zher2( 'upper', 3, alpha, x, 1, 0, y, 1, 0, A, 1, 3, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher2: lower_zeros (UPLO=L, x and y with zero elements — tests skip branch)', function t() { // eslint-disable-line max-len

	const A = new Complex128Array([
		1,
		0.5,
		2,
		1,
		0,
		0,
		3,
		0.5
	]);
	const x = new Complex128Array( [ 0, 0, 1, 0 ] );
	const y = new Complex128Array( [ 0, 0, 2, 0 ] );
	const alpha = new Complex128( 1, 0 );
	const result = zher2( 'lower', 2, alpha, x, 1, 0, y, 1, 0, A, 1, 2, 0 );
	assert.strictEqual( result, A );
	const Av = toArray( reinterpret( A, 0 ) );
	assert.strictEqual( Av[ 0 ], 1.0, 'A(0,0) real unchanged' );
	assert.strictEqual( Av[ 1 ], 0.0, 'A(0,0) imag forced to 0' );
	assert.strictEqual( Av[ 6 ], 7.0, 'A(1,1) updated' );
	assert.strictEqual( Av[ 7 ], 0.0, 'A(1,1) imag is 0' );
});

test( 'zher2: upper_zeros (x and y with zero elements — tests skip branch)', function t() { // eslint-disable-line max-len

	const tc = upper_zeros;
	const A = new Complex128Array([
		1,
		0,
		0,
		0,
		2,
		1,
		3,
		0
	]);
	const x = new Complex128Array( [ 0, 0, 1, 0 ] );
	const y = new Complex128Array( [ 0, 0, 2, 0 ] );
	const alpha = new Complex128( 1, 0 );
	const result = zher2( 'upper', 2, alpha, x, 1, 0, y, 1, 0, A, 1, 2, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

// strided validation tests

test( 'zher2: strided throws TypeError for invalid uplo', function t() {
	const alpha = new Complex128( 1, 0 );
	assert.throws( function throws() {
		strided( 'invalid', 2, alpha, new Complex128Array( 2 ), 1, 0, new Complex128Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'zher2: strided throws RangeError for negative N', function t() {
	const alpha = new Complex128( 1, 0 );
	assert.throws( function throws() {
		strided( 'upper', -1, alpha, new Complex128Array( 2 ), 1, 0, new Complex128Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zher2: strided throws RangeError for zero strideX', function t() {
	const alpha = new Complex128( 1, 0 );
	assert.throws( function throws() {
		strided( 'upper', 2, alpha, new Complex128Array( 2 ), 0, 0, new Complex128Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zher2: strided throws RangeError for zero strideY', function t() {
	const alpha = new Complex128( 1, 0 );
	assert.throws( function throws() {
		strided( 'upper', 2, alpha, new Complex128Array( 2 ), 1, 0, new Complex128Array( 2 ), 0, 0, new Complex128Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

// ZERO-SKIP CASES (ticket 0156) //

/**
* Returns a copy of a 6-by-6 matrix (`w` doubles per element) with its storage transposed.
*
* @private
* @param {Float64Array} A - matrix
* @param {integer} w - doubles per element
* @returns {Float64Array} transposed copy
*/
function zeroSkipTranspose( A, w ) {
	const out = new Float64Array( A.length );
	let i;
	let j;
	let k;
	for ( j = 0; j < 6; j++ ) {
		for ( i = 0; i < 6; i++ ) {
			for ( k = 0; k < w; k++ ) {
				out[ ( ( ( i * 6 ) + j ) * w ) + k ] = A[ ( ( i + ( j * 6 ) ) * w ) + k ];
			}
		}
	}
	return out;
}

/**
* Returns the inputs of a zero-skip case (as in `test/fortran/test_zher2.f90`, `zs_zher2`).
*
* @private
* @param {string} kind - `inf`, `nan` or `signed_zero`
* @returns {Object} `A` (interleaved doubles), `x`, `y`
*/
function zeroSkipInputs( kind ) {
	const Av = new Float64Array( 72 );
	const x = new Float64Array( [ 1, 1, 0, 0, 3, -1, 0, 0, 0, 0, 6, 0.5 ] );
	const y = new Float64Array( [ 2, 0, 0, 0, -1, 1, 1, 0, 0, 0, 5, -1 ] );
	let k;
	for ( k = 0; k < 36; k++ ) {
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

test( 'zher2: x(j) = y(j) = 0 skips column j as in the reference (upper): inf (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'inf' );
	A = new Complex128Array( v.A );
	zher2( 'upper', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipUpperInf.A, 'column-major' );
	v = zeroSkipInputs( 'inf' );
	A = new Complex128Array( zeroSkipTranspose( v.A, 2 ) );
	zher2( 'upper', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( reinterpret( A, 0 ), 2 ), zeroSkipUpperInf.A, 'row-major' );
});

test( 'zher2: x(j) = y(j) = 0 skips column j as in the reference (upper): nan (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'nan' );
	A = new Complex128Array( v.A );
	zher2( 'upper', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipUpperNan.A, 'column-major' );
	v = zeroSkipInputs( 'nan' );
	A = new Complex128Array( zeroSkipTranspose( v.A, 2 ) );
	zher2( 'upper', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( reinterpret( A, 0 ), 2 ), zeroSkipUpperNan.A, 'row-major' );
});

test( 'zher2: x(j) = y(j) = 0 skips column j as in the reference (upper): signed_zero (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'signed_zero' );
	A = new Complex128Array( v.A );
	zher2( 'upper', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipUpperSignedZero.A, 'column-major' );
	v = zeroSkipInputs( 'signed_zero' );
	A = new Complex128Array( zeroSkipTranspose( v.A, 2 ) );
	zher2( 'upper', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( reinterpret( A, 0 ), 2 ), zeroSkipUpperSignedZero.A, 'row-major' );
});

test( 'zher2: x(j) = y(j) = 0 skips column j as in the reference (lower): inf (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'inf' );
	A = new Complex128Array( v.A );
	zher2( 'lower', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipLowerInf.A, 'column-major' );
	v = zeroSkipInputs( 'inf' );
	A = new Complex128Array( zeroSkipTranspose( v.A, 2 ) );
	zher2( 'lower', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( reinterpret( A, 0 ), 2 ), zeroSkipLowerInf.A, 'row-major' );
});

test( 'zher2: x(j) = y(j) = 0 skips column j as in the reference (lower): nan (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'nan' );
	A = new Complex128Array( v.A );
	zher2( 'lower', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipLowerNan.A, 'column-major' );
	v = zeroSkipInputs( 'nan' );
	A = new Complex128Array( zeroSkipTranspose( v.A, 2 ) );
	zher2( 'lower', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( reinterpret( A, 0 ), 2 ), zeroSkipLowerNan.A, 'row-major' );
});

test( 'zher2: x(j) = y(j) = 0 skips column j as in the reference (lower): signed_zero (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'signed_zero' );
	A = new Complex128Array( v.A );
	zher2( 'lower', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipLowerSignedZero.A, 'column-major' );
	v = zeroSkipInputs( 'signed_zero' );
	A = new Complex128Array( zeroSkipTranspose( v.A, 2 ) );
	zher2( 'lower', 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( reinterpret( A, 0 ), 2 ), zeroSkipLowerSignedZero.A, 'row-major' );
});

/**
* Returns the inputs of the zero-pattern case (as in `test/fortran/test_zher2.f90`, `zs_parts_zher2`): slot `k` of
* four-column block `b` holds pattern `(b+k) mod 5` of the zero parts of `x(j)` and `y(j)`.
*
* @private
* @returns {Object} `A` (interleaved doubles, column-major 20-by-20), `x`, `y`
*/
function zeroSkipPartsInputs() {
	const px = [ 1, 0.5, 0, 2, 0, 0, 0, 0, 0, 0 ];
	const py = [ 0.5, -1, 1, 0, -1, 0.5, 0, 1.5, 0, 0 ];
	const Av = new Float64Array( 800 );
	const x = new Float64Array( 40 );
	const y = new Float64Array( 40 );
	let b;
	let k;
	let p;
	for ( k = 0; k < 400; k++ ) {
		Av[ 2 * k ] = 0.5 * ( k + 1 );
		Av[ ( 2 * k ) + 1 ] = 0.25 * ( k + 1 );
	}
	for ( b = 0; b < 5; b++ ) {
		for ( k = 0; k < 4; k++ ) {
			p = ( b + k ) % 5;
			x[ 2 * ( ( 4 * b ) + k ) ] = px[ 2 * p ];
			x[ ( 2 * ( ( 4 * b ) + k ) ) + 1 ] = px[ ( 2 * p ) + 1 ];
			y[ 2 * ( ( 4 * b ) + k ) ] = py[ 2 * p ];
			y[ ( 2 * ( ( 4 * b ) + k ) ) + 1 ] = py[ ( 2 * p ) + 1 ];
		}
	}
	return { 'A': Av, 'x': new Complex128Array( x ), 'y': new Complex128Array( y ) };
}

/**
* Returns a copy of a 20-by-20 complex matrix with its storage transposed.
*
* @private
* @param {Float64Array} A - interleaved matrix
* @returns {Float64Array} transposed copy
*/
function zeroSkipTranspose20( A ) {
	const out = new Float64Array( A.length );
	let i;
	let j;
	for ( j = 0; j < 20; j++ ) {
		for ( i = 0; i < 20; i++ ) {
			out[ 2 * ( ( i * 20 ) + j ) ] = A[ 2 * ( i + ( j * 20 ) ) ];
			out[ ( 2 * ( ( i * 20 ) + j ) ) + 1 ] = A[ ( 2 * ( i + ( j * 20 ) ) ) + 1 ];
		}
	}
	return out;
}

test( 'zher2: every zero pattern of x(j), y(j) in every slot of the four-column blocks, both layouts (ticket 0156)', function t() {
	const cases = [ [ 'upper', zeroSkipPartsUpper ], [ 'lower', zeroSkipPartsLower ] ];
	let A;
	let v;
	let c;
	for ( c = 0; c < cases.length; c++ ) {
		v = zeroSkipPartsInputs();
		A = new Complex128Array( v.A );
		zher2( cases[ c ][ 0 ], 20, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 20, 0 );
		assertReference( reinterpret( A, 0 ), cases[ c ][ 1 ].A, cases[ c ][ 0 ] + ' column-major' );
		v = zeroSkipPartsInputs();
		A = new Complex128Array( zeroSkipTranspose20( v.A ) );
		zher2( cases[ c ][ 0 ], 20, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 20, 1, 0 );
		assertReference( zeroSkipTranspose20( reinterpret( A, 0 ) ), cases[ c ][ 1 ].A, cases[ c ][ 0 ] + ' row-major' );
	}
});

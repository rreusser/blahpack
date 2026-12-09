// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zsymv from './../lib/strided.js';

// FIXTURES //

import upper_a1_b0 from './fixtures/upper_a1_b0.json' with { type: 'json' };
import lower_a2_b05 from './fixtures/lower_a2_b05.json' with { type: 'json' };
import n0 from './fixtures/n0.json' with { type: 'json' };
import a0_b1 from './fixtures/a0_b1.json' with { type: 'json' };
import roundoff_u_13 from './fixtures/roundoff_u_13.json' with { type: 'json' };
import roundoff_u_14_neg from './fixtures/roundoff_u_14_neg.json' with { type: 'json' };
import roundoff_l_13 from './fixtures/roundoff_l_13.json' with { type: 'json' };
import roundoff_l_14_neg from './fixtures/roundoff_l_14_neg.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

function toF64( cArr, n ) {
	return Array.prototype.slice.call( reinterpret( cArr, 0 ), 0, n );
}

// 4x4 upper symmetric: same matrix used in the Fortran test
function makeUpperA() {
	return new Complex128Array( new Float64Array( [
		2.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		1.0, 2.0, 5.0, -1.0, 0.0, 0.0, 0.0, 0.0,
		3.0, -1.0, 2.0, 1.0, 4.0, 2.0, 0.0, 0.0,
		0.5, 0.5, 1.0, -2.0, 3.0, 0.0, 6.0, -3.0
	] ) );
}

// 4x4 lower symmetric
function makeLowerA() {
	return new Complex128Array( new Float64Array( [
		2.0, 1.0, 1.0, 2.0, 3.0, -1.0, 0.5, 0.5,
		0.0, 0.0, 5.0, -1.0, 2.0, 1.0, 1.0, -2.0,
		0.0, 0.0, 0.0, 0.0, 4.0, 2.0, 3.0, 0.0,
		0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 6.0, -3.0
	] ) );
}

function makeX() {
	return new Complex128Array( new Float64Array( [
		1.0, 0.0, 0.0, 1.0, 2.0, -1.0, 1.0, 1.0
	] ) );
}

// TESTS //

test( 'zsymv: upper, alpha=1, beta=0', function t() {
	const tc = upper_a1_b0;
	const A = makeUpperA();
	const x = makeX();
	const y = new Complex128Array( 4 );
	const alpha = new Complex128( 1.0, 0.0 );
	const beta = new Complex128( 0.0, 0.0 );
	zsymv( 'upper', 4, alpha, A, 1, 4, 0, x, 1, 0, beta, y, 1, 0 );
	assertArrayClose( toF64( y, 8 ), tc.y, 1e-14, 'y' );
});

test( 'zsymv: lower, alpha=(2,1), beta=(0.5,0)', function t() {
	const tc = lower_a2_b05;
	const A = makeLowerA();
	const x = makeX();
	// y starts with the result from the upper test
	const tcPrev = upper_a1_b0;
	const y = new Complex128Array( new Float64Array( tcPrev.y ) );
	const alpha = new Complex128( 2.0, 1.0 );
	const beta = new Complex128( 0.5, 0.0 );
	zsymv( 'lower', 4, alpha, A, 1, 4, 0, x, 1, 0, beta, y, 1, 0 );
	assertArrayClose( toF64( y, 8 ), tc.y, 1e-14, 'y' );
});

test( 'zsymv: N=0 quick return', function t() {
	const tc = n0;
	const A = makeUpperA();
	const x = makeX();
	const y = new Complex128Array( new Float64Array( [ 99.0, 99.0 ] ) );
	const alpha = new Complex128( 2.0, 1.0 );
	const beta = new Complex128( 0.5, 0.0 );
	zsymv( 'upper', 0, alpha, A, 1, 4, 0, x, 1, 0, beta, y, 1, 0 );
	assertArrayClose( toF64( y, 2 ), tc.y, 1e-14, 'y' );
});

test( 'zsymv: alpha=0, beta=1 quick return', function t() {
	const tc = a0_b1;
	const A = makeUpperA();
	const x = makeX();
	const y = new Complex128Array( new Float64Array( [ 7.0, 3.0, 2.0, 5.0 ] ) );
	const alpha = new Complex128( 0.0, 0.0 );
	const beta = new Complex128( 1.0, 0.0 );
	zsymv( 'upper', 2, alpha, A, 1, 4, 0, x, 1, 0, beta, y, 1, 0 );
	assertArrayClose( toF64( y, 4 ), tc.y, 1e-14, 'y' );
});

test( 'zsymv: alpha=0, beta=0 zeroes y', function t() {
	const A = makeUpperA();
	const x = makeX();
	const y = new Complex128Array( new Float64Array( [ 7.0, 3.0, 2.0, 5.0 ] ) );
	const alpha = new Complex128( 0.0, 0.0 );
	const beta = new Complex128( 0.0, 0.0 );
	zsymv( 'upper', 2, alpha, A, 1, 4, 0, x, 1, 0, beta, y, 1, 0 );
	assertArrayClose( toF64( y, 4 ), [ 0.0, 0.0, 0.0, 0.0 ], 1e-14, 'y' );
});

test( 'zsymv: alpha=0, beta=2 scales y', function t() {
	const A = makeUpperA();
	const x = makeX();
	const y = new Complex128Array( new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] ) );
	const alpha = new Complex128( 0.0, 0.0 );
	const beta = new Complex128( 2.0, 0.0 );
	zsymv( 'upper', 2, alpha, A, 1, 4, 0, x, 1, 0, beta, y, 1, 0 );
	assertArrayClose( toF64( y, 4 ), [ 2.0, 4.0, 6.0, 8.0 ], 1e-14, 'y' );
});


// Diagonal update order (ticket 0161): Y(J) = Y(J) + TEMP1*A(J,J) + ALPHA*TEMP2 is (Y(J) + TEMP1*A(J,J)) + ALPHA*TEMP2.

/**
* Runs a Fortran `roundoff_*` case: A (lda = N), x and y formed from the fixture program's integer-modulus formulas.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {PositiveInteger} N - order of A
* @param {integer} incx - stride of x
* @param {integer} incy - stride of y
* @returns {Float64Array} output `y` (interleaved doubles)
*/
function runRoundoff( uplo, N, incx, incy ) {
	const nx = 1 + ( ( N - 1 ) * Math.abs( incx ) );
	const ny = 1 + ( ( N - 1 ) * Math.abs( incy ) );
	const A = new Float64Array( 2 * N * N );
	const x = new Float64Array( 2 * nx );
	const y = new Float64Array( 2 * ny );
	let k;
	for ( k = 1; k <= N * N; k++ ) {
		A[ ( 2 * k ) - 2 ] = ( ( ( k * 37 ) % 101 ) / 53.0 ) - 0.9;
		A[ ( 2 * k ) - 1 ] = 0.45 - ( ( ( k * 29 ) % 89 ) / 71.0 );
	}
	for ( k = 1; k <= nx; k++ ) {
		x[ ( 2 * k ) - 2 ] = ( ( ( k * 17 ) % 43 ) / 9.0 ) - 2.1;
		x[ ( 2 * k ) - 1 ] = ( ( ( k * 13 ) % 31 ) / 13.0 ) + 0.1;
	}
	for ( k = 1; k <= ny; k++ ) {
		y[ ( 2 * k ) - 2 ] = ( ( ( k * 7 ) % 19 ) / 3.0 ) - 2.0;
		y[ ( 2 * k ) - 1 ] = 1.0 - ( ( ( k * 11 ) % 23 ) / 17.0 );
	}
	zsymv( uplo, N, new Complex128( 0.7, -0.3 ), new Complex128Array( A.buffer ), 1, N, 0, new Complex128Array( x.buffer ), incx, ( incx < 0 ) ? ( N - 1 ) * -incx : 0, new Complex128( 1.1, 0.2 ), new Complex128Array( y.buffer ), incy, ( incy < 0 ) ? ( N - 1 ) * -incy : 0 ); // eslint-disable-line max-len
	return y;
}

test( 'zsymv: roundoff_u_13 (upper diagonal update, left to right)', function t() {
	assertReference( runRoundoff( 'upper', 13, 1, 1 ), roundoff_u_13.y, 'y' );
});

test( 'zsymv: roundoff_u_14_neg (upper diagonal update, left to right; non-unit strides)', function t() {
	assertReference( runRoundoff( 'upper', 14, -1, 2 ), roundoff_u_14_neg.y, 'y' );
});

test( 'zsymv: roundoff_l_13 (lower)', function t() {
	assertReference( runRoundoff( 'lower', 13, 1, 1 ), roundoff_l_13.y, 'y' );
});

test( 'zsymv: roundoff_l_14_neg (lower; non-unit strides)', function t() {
	assertReference( runRoundoff( 'lower', 14, 2, -1 ), roundoff_l_14_neg.y, 'y' );
});

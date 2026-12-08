

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgebrd from './../lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';

// FIXTURES //

import upper_4x3 from './fixtures/upper_4x3.json' with { type: 'json' };
import lower_3x4 from './fixtures/lower_3x4.json' with { type: 'json' };
import square_6x6 from './fixtures/square_6x6.json' with { type: 'json' };
import m_zero from './fixtures/m_zero.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import one_by_one from './fixtures/one_by_one.json' with { type: 'json' };
import upper_35x33 from './fixtures/upper_35x33.json' with { type: 'json' };
import lower_33x35 from './fixtures/lower_33x35.json' with { type: 'json' };

// VARIABLES //

// SIN and COS of the integer arguments (up to 105) where the reference test's libm (gfortran on macOS, which made
// the fixtures) rounds differently from Math.sin and Math.cos, as IEEE 754 bit patterns. makeBigMatrix uses them so
// that both start from the same matrix.
const LIBM_SIN = {
	'4': 'BFE837B9DDDC1EAF',
	'21': '3FEAC5E20BB0D7EC',
	'24': 'BFECFA7F7919140F',
	'26': '3FE866E0FAC32583',
	'62': 'BFE7A75E46BE2C4F',
	'65': '3FEA75616B39C16B',
	'89': '3FEB85B046482601'
};
const LIBM_COS = {
	'6': '3FEEB9B7097822F5',
	'20': '3FDA1E043964A840',
	'56': '3FEB4D94415EA8B9',
	'57': '3FECCBB58412D0B7',
	'62': '3FE58D5EE479A66F',
	'87': '3FE23B650D91BF24'
};
const VIEW = new DataView( new ArrayBuffer( 8 ) );


// FUNCTIONS //

/**
* Returns the double with the given IEEE 754 bit pattern.
*
* @private
* @param {string} hex - 16 hex digits
* @returns {number} value
*/
function fromHex( hex ) {
	VIEW.setBigUint64( 0, BigInt( '0x' + hex ) );
	return VIEW.getFloat64( 0 );
}

/**
* Returns SIN of an integer argument as the reference test computes it.
*
* @private
* @param {integer} k - argument
* @returns {number} sine
*/
function libmSin( k ) {
	return ( LIBM_SIN[ k ] ) ? fromHex( LIBM_SIN[ k ] ) : Math.sin( k );
}

/**
* Returns COS of an integer argument as the reference test computes it.
*
* @private
* @param {integer} k - argument
* @returns {number} cosine
*/
function libmCos( k ) {
	return ( LIBM_COS[ k ] ) ? fromHex( LIBM_COS[ k ] ) : Math.cos( k );
}

/**
* Asserts that an output matches its Fortran fixture: bit for bit in the reference-exact mode, normwise otherwise.
*
* In the default mode zlarfg's dznrm2 keeps its own summation order (ticket 0133), so entries at rounding level
* differ from the reference; the default mode divides each error by the array's largest |expected|.
*
* @private
* @param {Array} actual - actual values
* @param {Array} expected - expected values
* @param {number} tol - normwise tolerance (default mode)
* @param {string} msg - assertion message
*/
function assertFixture( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	if ( EXACT ) {
		for ( i = 0; i < expected.length; i++ ) {
			assert.strictEqual( actual[ i ], expected[ i ], msg + '[' + i + ']' );
		}
		return;
	}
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
* Generates a diagonally dominant complex matrix.
* A(i,j) = (delta_ij * (i+j+10) + sin(i+2*j), cos(2*i+j))
* Matches the Fortran test (1-based i,j in Fortran = 0-based i,j + 1 here).
*
* @param {number} M - rows
* @param {number} N - columns
* @returns {Complex128Array} complex array, column-major
*/
function makeBigMatrix( M, N ) {
	const A = new Complex128Array( M * N );
	const Av = reinterpret( A, 0 );
	let i, j, idx, fi, fj;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			fi = i + 1; // 1-based
			fj = j + 1;
			idx = 2 * ( j * M + i );
			if ( i === j ) {
				Av[ idx ] = ( fi + fj + 10 ) + libmSin( fi + 2 * fj );
				Av[ idx + 1 ] = libmCos( 2 * fi + fj );
			} else {
				Av[ idx ] = libmSin( fi + 2 * fj );
				Av[ idx + 1 ] = libmCos( 2 * fi + fj );
			}
		}
	}
	return A;
}

// TESTS //

test( 'zgebrd: upper_4x3 (M > N, upper bidiagonal)', function t() {
	const tc = upper_4x3;

	const A = new Complex128Array([
		1, 2, 3, 4, 5, 6, 7, 8,
		9, 1, 2, 3, 4, 5, 6, 7,
		8, 9, 1, 2, 3, 4, 5, 6
	]);
	const d = new Float64Array( 3 );
	const e = new Float64Array( 2 );
	const TAUQ = new Complex128Array( 3 );
	const TAUP = new Complex128Array( 3 );
	const WORK = new Complex128Array( 100 );

	const info = zgebrd( 4, 3, A, 1, 4, 0, d, 1, 0, e, 1, 0, TAUQ, 1, 0, TAUP, 1, 0, WORK, 1, 0 );

	assert.equal( info, tc.info );
	assertFixture( Array.from( reinterpret( A, 0 ) ), tc.a, 1e-14, 'a' );
	assertFixture( Array.from( d ), tc.d, 1e-14, 'd' );
	assertFixture( Array.from( e ), tc.e, 1e-14, 'e' );
	assertFixture( Array.from( reinterpret( TAUQ, 0 ) ), tc.tauq, 1e-14, 'tauq' );
	assertFixture( Array.from( reinterpret( TAUP, 0 ) ), tc.taup, 1e-14, 'taup' );
});

test( 'zgebrd: lower_3x4 (M < N, lower bidiagonal)', function t() {
	const tc = lower_3x4;

	const A = new Complex128Array([
		1, 2, 3, 4, 5, 6,
		7, 8, 9, 1, 2, 3,
		4, 5, 6, 7, 8, 9,
		1, 2, 3, 4, 5, 6
	]);
	const d = new Float64Array( 3 );
	const e = new Float64Array( 2 );
	const TAUQ = new Complex128Array( 3 );
	const TAUP = new Complex128Array( 3 );
	const WORK = new Complex128Array( 100 );

	const info = zgebrd( 3, 4, A, 1, 3, 0, d, 1, 0, e, 1, 0, TAUQ, 1, 0, TAUP, 1, 0, WORK, 1, 0 );

	assert.equal( info, tc.info );
	assertFixture( Array.from( reinterpret( A, 0 ) ), tc.a, 1e-14, 'a' );
	assertFixture( Array.from( d ), tc.d, 1e-14, 'd' );
	assertFixture( Array.from( e ), tc.e, 1e-14, 'e' );
	assertFixture( Array.from( reinterpret( TAUQ, 0 ) ), tc.tauq, 1e-14, 'tauq' );
	assertFixture( Array.from( reinterpret( TAUP, 0 ) ), tc.taup, 1e-14, 'taup' );
});

test( 'zgebrd: square_6x6', function t() {
	const tc = square_6x6;

	const A = new Complex128Array([
		5, 1, 0, 2, 1, -1, 0, 0, 3, 0, 0, 1,
		2, 0, 6, -1, 0, 3, 1, 0, 0, 0, 4, 2,
		0, 1, 1, 0, 7, 0, 0, -2, 2, 1, 0, 0,
		3, 0, 0, 1, 0, -1, 8, 0, 1, 0, 0, 3,
		1, -1, 0, 0, 2, 0, 0, 1, 9, 0, 1, -2,
		0, 2, 1, -1, 0, 0, 3, 0, 0, 1, 10, 0
	]);
	const d = new Float64Array( 6 );
	const e = new Float64Array( 5 );
	const TAUQ = new Complex128Array( 6 );
	const TAUP = new Complex128Array( 6 );
	const WORK = new Complex128Array( 400 );

	const info = zgebrd( 6, 6, A, 1, 6, 0, d, 1, 0, e, 1, 0, TAUQ, 1, 0, TAUP, 1, 0, WORK, 1, 0 );

	assert.equal( info, tc.info );
	assertFixture( Array.from( reinterpret( A, 0 ) ), tc.a, 1e-13, 'a' );
	assertFixture( Array.from( d ), tc.d, 1e-13, 'd' );
	assertFixture( Array.from( e ), tc.e, 1e-13, 'e' );
	assertFixture( Array.from( reinterpret( TAUQ, 0 ) ), tc.tauq, 1e-13, 'tauq' );
	assertFixture( Array.from( reinterpret( TAUP, 0 ) ), tc.taup, 1e-13, 'taup' );
});

test( 'zgebrd: m_zero (quick return)', function t() {
	const tc = m_zero;
	const A = new Complex128Array( 1 );
	const d = new Float64Array( 1 );
	const e = new Float64Array( 1 );
	const TAUQ = new Complex128Array( 1 );
	const TAUP = new Complex128Array( 1 );
	const WORK = new Complex128Array( 5 );

	const info = zgebrd( 0, 3, A, 1, 1, 0, d, 1, 0, e, 1, 0, TAUQ, 1, 0, TAUP, 1, 0, WORK, 1, 0 );

	assert.equal( info, tc.info );
});

test( 'zgebrd: n_zero (quick return)', function t() {
	const tc = n_zero;
	const A = new Complex128Array( 1 );
	const d = new Float64Array( 1 );
	const e = new Float64Array( 1 );
	const TAUQ = new Complex128Array( 1 );
	const TAUP = new Complex128Array( 1 );
	const WORK = new Complex128Array( 5 );

	const info = zgebrd( 3, 0, A, 1, 3, 0, d, 1, 0, e, 1, 0, TAUQ, 1, 0, TAUP, 1, 0, WORK, 1, 0 );

	assert.equal( info, tc.info );
});

test( 'zgebrd: one_by_one', function t() {
	const tc = one_by_one;

	const A = new Complex128Array([ 5, 3 ]);
	const d = new Float64Array( 1 );
	const e = new Float64Array( 1 );
	const TAUQ = new Complex128Array( 1 );
	const TAUP = new Complex128Array( 1 );
	const WORK = new Complex128Array( 5 );

	const info = zgebrd( 1, 1, A, 1, 1, 0, d, 1, 0, e, 1, 0, TAUQ, 1, 0, TAUP, 1, 0, WORK, 1, 0 );

	assert.equal( info, tc.info );
	assertFixture( Array.from( reinterpret( A, 0 ) ), tc.a, 1e-14, 'a' );
	assertFixture( Array.from( d ), tc.d, 1e-14, 'd' );
	assertFixture( Array.from( reinterpret( TAUQ, 0 ) ), tc.tauq, 1e-14, 'tauq' );
	assertFixture( Array.from( reinterpret( TAUP, 0 ) ), tc.taup, 1e-14, 'taup' );
});

test( 'zgebrd: upper_35x33 (M > N, small lwork; unblocked below the crossover)', function t() {
	const tc = upper_35x33;

	const A = makeBigMatrix( 35, 33 );
	const d = new Float64Array( 33 );
	const e = new Float64Array( 32 );
	const TAUQ = new Complex128Array( 33 );
	const TAUP = new Complex128Array( 33 );

	const smallLwork = ( 35 + 33 ) * 2;
	const WORK = new Complex128Array( smallLwork );

	const info = zgebrd( 35, 33, A, 1, 35, 0, d, 1, 0, e, 1, 0, TAUQ, 1, 0, TAUP, 1, 0, WORK, 1, 0 );

	assert.equal( info, tc.info );
	assertFixture( Array.from( d ), tc.d, 1e-10, 'd' );
	assertFixture( Array.from( e ), tc.e, 1e-10, 'e' );
});

test( 'zgebrd: upper_35x33 (M > N, tiny lwork; unblocked)', function t() {
	const tc = upper_35x33;

	const A = makeBigMatrix( 35, 33 );
	const d = new Float64Array( 33 );
	const e = new Float64Array( 32 );
	const TAUQ = new Complex128Array( 33 );
	const TAUP = new Complex128Array( 33 );

	const tinyLwork = 35;
	const WORK = new Complex128Array( tinyLwork );

	const info = zgebrd( 35, 33, A, 1, 35, 0, d, 1, 0, e, 1, 0, TAUQ, 1, 0, TAUP, 1, 0, WORK, 1, 0 );

	assert.equal( info, tc.info );
	assertFixture( Array.from( d ), tc.d, 1e-10, 'd' );
	assertFixture( Array.from( e ), tc.e, 1e-10, 'e' );
});

test( 'zgebrd: upper_35x33 (M > N; below ILAENV\'s crossover NX = 128, so unblocked as in the reference)', function t() {
	const tc = upper_35x33;

	const A = makeBigMatrix( 35, 33 );
	const d = new Float64Array( 33 );
	const e = new Float64Array( 32 );
	const TAUQ = new Complex128Array( 33 );
	const TAUP = new Complex128Array( 33 );
	const WORK = new Complex128Array( ( 35 + 33 ) * 32 );

	const info = zgebrd( 35, 33, A, 1, 35, 0, d, 1, 0, e, 1, 0, TAUQ, 1, 0, TAUP, 1, 0, WORK, 1, 0 );

	assert.equal( info, tc.info );
	assertFixture( Array.from( d ), tc.d, 1e-12, 'd' );
	assertFixture( Array.from( e ), tc.e, 1e-12, 'e' );
	assertFixture( Array.from( reinterpret( TAUQ, 0 ) ), tc.tauq, 1e-12, 'tauq' );
	assertFixture( Array.from( reinterpret( TAUP, 0 ) ), tc.taup, 1e-12, 'taup' );
});

test( 'zgebrd: lower_33x35 (M < N; below ILAENV\'s crossover NX = 128, so unblocked as in the reference)', function t() {
	const tc = lower_33x35;

	const A = makeBigMatrix( 33, 35 );
	const d = new Float64Array( 33 );
	const e = new Float64Array( 32 );
	const TAUQ = new Complex128Array( 33 );
	const TAUP = new Complex128Array( 33 );
	const WORK = new Complex128Array( ( 33 + 35 ) * 32 );

	const info = zgebrd( 33, 35, A, 1, 33, 0, d, 1, 0, e, 1, 0, TAUQ, 1, 0, TAUP, 1, 0, WORK, 1, 0 );

	assert.equal( info, tc.info );
	assertFixture( Array.from( d ), tc.d, 1e-12, 'd' );
	assertFixture( Array.from( e ), tc.e, 1e-12, 'e' );
	assertFixture( Array.from( reinterpret( TAUQ, 0 ) ), tc.tauq, 1e-12, 'tauq' );
	assertFixture( Array.from( reinterpret( TAUP, 0 ) ), tc.taup, 1e-12, 'taup' );
});

test( 'zgebrd: 40x36 (between the old crossover 32 and ILAENV\'s NX = 128) runs unblocked, as the reference does, leaving WORK past max(M,N) untouched', function t() {
	const M = 40;
	const N = 36;
	const lwork = ( M + N ) * 32;
	const A = new Complex128Array( M * N );
	const av = reinterpret( A, 0 );
	const WORK = new Complex128Array( lwork );
	const wv = reinterpret( WORK, 0 );
	let i;
	for ( i = 0; i < 2 * M * N; i++ ) {
		av[ i ] = Math.sin( ( 0.37 * i * i ) + 1.3 );
	}
	wv.fill( NaN );
	zgebrd( M, N, A, 1, M, 0, new Float64Array( N ), 1, 0, new Float64Array( N - 1 ), 1, 0, new Complex128Array( N ), 1, 0, new Complex128Array( N ), 1, 0, WORK, 1, 0 );
	for ( i = 2 * M; i < 2 * lwork; i++ ) {
		assert.ok( Number.isNaN( wv[ i ] ), 'WORK[' + i + '] untouched' );
	}
});

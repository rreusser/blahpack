/* eslint-disable no-restricted-syntax, max-lines */

// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zsytf2rk from './../lib/strided.js';
import battery from './fixtures/battery.json' with { type: 'json' };


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zsytf2_rk.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
const FIXTURES = lines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

/**
* Finds a test case by name.
*
* @private
* @param {string} name - test case name
* @returns {Object} fixture
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < FIXTURES.length; i++ ) {
		if ( FIXTURES[ i ].name === name ) {
			return FIXTURES[ i ];
		}
	}
	return null;
}

/**
* Asserts two scalars are approximately equal.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts two arrays are element-wise approximately equal.
*
* @private
* @param {ArrayLikeObject} actual - actual array
* @param {ArrayLikeObject} expected - expected array
* @param {number} tol - tolerance
* @param {string} msg - message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Converts Fortran 1-based IPIV to 0-based JS IPIV.
*
* @private
* @param {ArrayLikeObject} fipiv - Fortran IPIV array
* @returns {Array} 0-based JS IPIV array
*/
function convertIPIV( fipiv ) {
	const out = [];
	let i;
	for ( i = 0; i < fipiv.length; i++ ) {
		if ( fipiv[ i ] > 0 ) {
			out.push( fipiv[ i ] - 1 );
		} else {
			out.push( fipiv[ i ] );
		}
	}
	return out;
}

/**
* Converts a typed array to a plain array.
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

/**
* Runs a single factorization test case.
*
* @private
* @param {string} caseName - fixture case name
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - matrix order
* @param {Array} aInit - interleaved initial `A`
*/
function runCase( caseName, uplo, N, aInit ) {
	const A = new Complex128Array( aInit );
	const e = new Complex128Array( N );
	const ipiv = new Int32Array( N );
	const tc = findCase( caseName );
	const info = zsytf2rk( uplo, N, A, 1, N, 0, e, 1, 0, ipiv, 1, 0 );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.a, 1e-12, caseName + ': a' ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( e, 0 ) ), tc.e, 1e-12, caseName + ': e' ); // eslint-disable-line max-len
	assert.equal( info, tc.info, caseName + ': info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), caseName + ': ipiv' );
}


// TESTS //

test( 'zsytf2_rk: upper_4x4 complex symmetric', function t() {
	const a = [
		4,
		0.5,
		0,
		0,
		0,
		0,
		0,
		0,
		1,
		2,
		5,
		-0.5,
		0,
		0,
		0,
		0,
		3,
		-1,
		2,
		1,
		7,
		1,
		0,
		0,
		0.5,
		0.5,
		1,
		-2,
		3,
		0,
		6,
		-1
	];
	runCase( 'upper_4x4', 'upper', 4, a );
});

test( 'zsytf2_rk: lower_4x4 complex symmetric', function t() {
	const a = [
		4,
		0.5,
		1,
		2,
		3,
		-1,
		0.5,
		0.5,
		0,
		0,
		5,
		-0.5,
		2,
		1,
		1,
		-2,
		0,
		0,
		0,
		0,
		7,
		1,
		3,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		6,
		-1
	];
	runCase( 'lower_4x4', 'lower', 4, a );
});

test( 'zsytf2_rk: indef_upper_4x4 (2x2 pivots)', function t() {
	const a = [
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		1,
		1,
		0,
		0,
		0,
		0,
		0,
		0,
		2,
		-1,
		4,
		2,
		0,
		0,
		0,
		0,
		3,
		0.5,
		5,
		-1,
		6,
		1.5,
		0,
		0
	];
	runCase( 'indef_upper_4x4', 'upper', 4, a );
});

test( 'zsytf2_rk: indef_lower_4x4 (2x2 pivots)', function t() {
	const a = [
		0,
		0,
		1,
		1,
		2,
		-1,
		3,
		0.5,
		0,
		0,
		0,
		0,
		4,
		2,
		5,
		-1,
		0,
		0,
		0,
		0,
		0,
		0,
		6,
		1.5,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0
	];
	runCase( 'indef_lower_4x4', 'lower', 4, a );
});

test( 'zsytf2_rk: n1_lower', function t() {
	const a = [ 5, 1 ];
	runCase( 'n1_lower', 'lower', 1, a );
});

test( 'zsytf2_rk: n=0 quick return', function t() {
	const A = new Complex128Array( 0 );
	const e = new Complex128Array( 0 );
	const ipiv = new Int32Array( 0 );
	const info = zsytf2rk( 'lower', 0, A, 1, 1, 0, e, 1, 0, ipiv, 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'zsytf2_rk: singular_lower (info > 0)', function t() {
	const a = [
		1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		2,
		0
	];
	runCase( 'singular_lower', 'lower', 3, a );
});

test( 'zsytf2_rk: singular_upper (info > 0)', function t() {
	const a = [
		1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		2,
		0
	];
	runCase( 'singular_upper', 'upper', 3, a );
});

test( 'zsytf2_rk: rook_upper_5x5 (tiny diagonal forces rook pivots/swaps)', function t() {
	const a = [
		0.03,
		0.01,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0.06,
		0.01,
		3,
		-0.5,
		0,
		0,
		0,
		0,
		0,
		0,
		0.05,
		-0.01,
		0.1,
		0.02,
		2,
		0.5,
		0,
		0,
		0,
		0,
		200,
		1,
		0.2,
		-0.1,
		0.4,
		0.2,
		0.02,
		0,
		0,
		0,
		100,
		-2,
		0.3,
		0.1,
		0.5,
		-0.2,
		100,
		1,
		0.01,
		0
	];
	runCase( 'rook_upper_5x5', 'upper', 5, a );
});

test( 'zsytf2_rk: rook_lower_5x5 (tiny diagonal forces rook pivots/swaps)', function t() {
	const a = [
		0.01,
		0,
		0.3,
		-0.1,
		0.5,
		0.2,
		100,
		-1,
		100,
		2,
		0,
		0,
		0.02,
		0,
		0.4,
		-0.2,
		0.2,
		0.1,
		200,
		-1,
		0,
		0,
		0,
		0,
		2,
		0.5,
		0.1,
		-0.02,
		0.05,
		0.01,
		0,
		0,
		0,
		0,
		0,
		0,
		3,
		-0.5,
		0.06,
		-0.01,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0.03,
		0.01
	];
	runCase( 'rook_lower_5x5', 'lower', 5, a );
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for UPLO = 'U' and 'L' and N up to 12 with
// LDA = N or more, complex symmetric matrices (random modulus and phase) from
// thirteen families (diagonally dominant, zero diagonal, tiny diagonal,
// log-spread off-diagonals so the rook search loops, one row/column of large
// entries first, in the middle or last, one zero row/column, log-uniform,
// small Gaussian integers with exact ties in CABS1 between different re/im
// splits, every entry below SFMIN, log-uniform around SFMIN, rank one, a tiny
// diagonal with huge off-diagonals, log-uniform over 1e-300..1e300), plus cases
// found by mutating base.js, with the reference outputs A, E, IPIV and INFO
// (`test/fortran/test_zsytf2_rk.f90`; A0, A and E as re/im pairs). Each case
// runs twice: column-major with the reference's LDA, the unused triangle and
// the rows past N poisoned with NaN, E and IPIV poisoned, and a sentinel tail
// past every array; the outputs must match the reference bit for bit and the
// poison must survive. Then row-major A with padded rows, strided E and IPIV
// and nonzero offsets, which must agree with the first run bit for bit; there
// the unused triangle holds finite poison instead of NaN, so a stray swap
// through it shows. Every poisoned slot holds its own value, and each must
// keep it.

const SENTINEL = 4.9896007738368e+291; // 2^969
const TWO_M20 = 9.5367431640625e-7; // 2^-20
const IPIV_POISON = -987654;

/**
* Returns a battery case's number, or a NaN, from its fixture value.
*
* @private
* @param {*} v - fixture value
* @returns {number} number
*/
function num( v ) {
	return ( v === 'NaN' ) ? NaN : v;
}

/**
* Returns the poison for Float64 slot `idx`: a distinct power-of-two multiple of 2^969, exact for every index used here.
*
* @private
* @param {NonNegativeInteger} idx - slot index
* @returns {number} poison
*/
function sentinel( idx ) {
	return SENTINEL * ( 1.0 + ( idx * TWO_M20 ) );
}

/**
* Tests whether `(i,j)` lies in the referenced triangle.
*
* @private
* @param {string} uplo - `'U'` or `'L'`
* @param {NonNegativeInteger} i - row
* @param {NonNegativeInteger} j - column
* @returns {boolean} boolean
*/
function inTri( uplo, i, j ) {
	return ( uplo === 'U' ) ? ( i <= j ) : ( i >= j );
}

/**
* Runs one battery case in a given layout and returns its outputs (re/im pairs), asserting that every poisoned slot kept its poison.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout in complex elements (`sA1`, `sA2`, `oA`, `sE`, `oE`, `sP`, `oP`, `pad`, `nanTri`: NaN, rather than finite poison, in the unused triangle)
* @param {string} msg - message
* @returns {Object} outputs (`A` as N*N column-major re/im pairs, `e`, `ipiv`, `info`)
*/
function runBattery( tc, lay, msg ) {
	const N = tc.N;
	const A = new Complex128Array( lay.oA + ( lay.sA1 * N ) + ( lay.sA2 * N ) + lay.pad );
	const E = new Complex128Array( lay.oE + ( lay.sE * N ) + lay.pad );
	const P = new Int32Array( lay.oP + ( lay.sP * N ) + lay.pad );
	const Av = reinterpret( A, 0 );
	const Ev = reinterpret( E, 0 );
	const out = {
		'A': [],
		'e': [],
		'ipiv': []
	};
	const inA = new Set();
	let idx;
	let i;
	let j;
	let c;
	for ( idx = 0; idx < Av.length; idx++ ) {
		Av[ idx ] = sentinel( idx );
	}
	for ( idx = 0; idx < Ev.length; idx++ ) {
		Ev[ idx ] = sentinel( idx );
	}
	P.fill( IPIV_POISON - 1 );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = 2 * ( lay.oA + ( i * lay.sA1 ) + ( j * lay.sA2 ) );
			for ( c = 0; c < 2; c++ ) {
				inA.add( idx + c );
				if ( inTri( tc.uplo, i, j ) ) {
					Av[ idx + c ] = num( tc.A0[ ( 2 * ( i + ( j * tc.lda ) ) ) + c ] );
				} else {
					Av[ idx + c ] = ( lay.nanTri ) ? NaN : -sentinel( idx + c );
				}
			}
		}
		Ev[ 2 * ( lay.oE + ( j * lay.sE ) ) ] = NaN;
		Ev[ ( 2 * ( lay.oE + ( j * lay.sE ) ) ) + 1 ] = NaN;
		P[ lay.oP + ( j * lay.sP ) ] = IPIV_POISON;
	}
	out.info = zsytf2rk( ( tc.uplo === 'U' ) ? 'upper' : 'lower', N, A, lay.sA1, lay.sA2, lay.oA, E, lay.sE, lay.oE, P, lay.sP, lay.oP ); // eslint-disable-line max-len
	for ( idx = 0; idx < Av.length; idx++ ) {
		if ( !inA.has( idx ) ) {
			assert.ok( Av[ idx ] === sentinel( idx ), msg + ': slot ' + idx + ' outside A was written' );
		}
	}
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = 2 * ( lay.oA + ( i * lay.sA1 ) + ( j * lay.sA2 ) );
			for ( c = 0; c < 2; c++ ) {
				if ( inTri( tc.uplo, i, j ) || lay.nanTri ) {
					out.A.push( Av[ idx + c ] );
				} else {
					assert.ok( Av[ idx + c ] === -sentinel( idx + c ), msg + ': unused triangle slot ' + ( idx + c ) + ' was written' );
					out.A.push( NaN );
				}
			}
		}
		out.e.push( Ev[ 2 * ( lay.oE + ( j * lay.sE ) ) ] );
		out.e.push( Ev[ ( 2 * ( lay.oE + ( j * lay.sE ) ) ) + 1 ] );
		out.ipiv.push( P[ lay.oP + ( j * lay.sP ) ] );
	}
	for ( idx = 0; idx < Ev.length; idx++ ) {
		c = ( idx >> 1 ) - lay.oE;
		if ( c < 0 || c % lay.sE !== 0 || c / lay.sE >= N ) {
			assert.ok( Ev[ idx ] === sentinel( idx ), msg + ': slot ' + idx + ' outside E was written' );
		}
	}
	for ( idx = 0; idx < P.length; idx++ ) {
		if ( idx < lay.oP || ( idx - lay.oP ) % lay.sP !== 0 || ( idx - lay.oP ) / lay.sP >= N ) {
			assert.equal( P[ idx ], IPIV_POISON - 1, msg + ': slot ' + idx + ' outside IPIV was written' );
		}
	}
	return out;
}

test( 'zsytf2_rk.strided: reference battery (A, E, IPIV, INFO; poisoned storage; sentinels; layout invariance)', function t() {
	const unit = {
		'sA1': 1,
		'sA2': 0,
		'oA': 0,
		'sE': 1,
		'oE': 0,
		'sP': 1,
		'oP': 0,
		'pad': 3,
		'nanTri': true
	};
	const strided = {
		'sA1': 0,
		'sA2': 1,
		'oA': 5,
		'sE': 2,
		'oE': 1,
		'sP': 3,
		'oP': 2,
		'pad': 2,
		'nanTri': false
	};
	let expected;
	let other;
	let base;
	let tc;
	let i;
	let j;
	let k;
	let c;
	assert.ok( battery.length > 0, 'battery is not empty' );
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		unit.sA2 = tc.lda;
		strided.sA1 = tc.N + 2;
		base = runBattery( tc, unit, tc.name );
		expected = [];
		for ( j = 0; j < tc.N; j++ ) {
			for ( i = 0; i < tc.N; i++ ) {
				for ( c = 0; c < 2; c++ ) {
					expected.push( ( inTri( tc.uplo, i, j ) ) ? num( tc.A[ ( 2 * ( i + ( j * tc.lda ) ) ) + c ] ) : NaN );
				}
			}
		}
		assert.equal( base.info, tc.info, tc.name + ': info' );
		assert.deepStrictEqual( base.ipiv, convertIPIV( tc.ipiv ), tc.name + ': IPIV' );
		assert.deepStrictEqual( base.e, tc.e.map( num ), tc.name + ': E' );
		assert.deepStrictEqual( base.A, expected, tc.name + ': A' );
		other = runBattery( tc, strided, tc.name + ': strided' );
		assert.deepStrictEqual( other, base, tc.name + ': strided layout agrees' );
	}
});

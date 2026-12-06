/* eslint-disable no-restricted-syntax, max-lines */

// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import dsytf2rk from './../lib/strided.js';
import battery from './fixtures/battery.json' with { type: 'json' };


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dsytf2_rk.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
const FIXTURES = lines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

/**
* Finds a test case by name.
*
* @private
* @param {string} name - test case name
* @returns {Object} fixture object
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
* @param {string} msg - assertion message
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
* @param {TypedArray} arr - input typed array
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
* @param {Array} aInit - initial `A` array as plain JS array
*/
function runCase( caseName, uplo, N, aInit ) {
	const ipiv = new Int32Array( N );
	const e = new Float64Array( N );
	const A = new Float64Array( aInit );
	const tc = findCase( caseName );
	const info = dsytf2rk( uplo, N, A, 1, N, 0, e, 1, 0, ipiv, 1, 0 );
	assertArrayClose( A, tc.a, 1e-13, caseName + ': a' );
	assertArrayClose( e, tc.e, 1e-13, caseName + ': e' );
	assert.equal( info, tc.info, caseName + ': info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), caseName + ': ipiv' );
}


// TESTS //

test( 'dsytf2_rk: 4x4_lower (tridiagonal)', function t() {
	runCase( '4x4_lower', 'lower', 4, [ 2, -1, 0, 0, 0, 2, -1, 0, 0, 0, 2, -1, 0, 0, 0, 2 ] ); // eslint-disable-line max-len
});

test( 'dsytf2_rk: 4x4_upper (tridiagonal)', function t() {
	runCase( '4x4_upper', 'upper', 4, [ 2, 0, 0, 0, -1, 2, 0, 0, 0, -1, 2, 0, 0, 0, -1, 2 ] ); // eslint-disable-line max-len
});

test( 'dsytf2_rk: 4x4_indef_lower (forces 2x2 pivots)', function t() {
	runCase( '4x4_indef_lower', 'lower', 4, [ 0, 1, 2, 3, 0, 0, 4, 5, 0, 0, 0, 6, 0, 0, 0, 0 ] ); // eslint-disable-line max-len
});

test( 'dsytf2_rk: 4x4_indef_upper (forces 2x2 pivots)', function t() {
	runCase( '4x4_indef_upper', 'upper', 4, [ 0, 0, 0, 0, 1, 0, 0, 0, 2, 4, 0, 0, 3, 5, 6, 0 ] ); // eslint-disable-line max-len
});

test( 'dsytf2_rk: n=1 lower', function t() {
	runCase( 'n1_lower', 'lower', 1, [ 5 ] );
});

test( 'dsytf2_rk: n=0 quick return', function t() {
	const ipiv = new Int32Array( 0 );
	const e = new Float64Array( 0 );
	const A = new Float64Array( 0 );
	const info = dsytf2rk( 'lower', 0, A, 1, 1, 0, e, 1, 0, ipiv, 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'dsytf2_rk: 5x5_lower (well-conditioned)', function t() {
	runCase( '5x5_lower', 'lower', 5, [ 4, 1, -2, 0.5, 1.5, 0, -3, 1, 2, 0, 0, 0, 5, -1, 0.5, 0, 0, 0, 2, 1, 0, 0, 0, 0, -4 ] ); // eslint-disable-line max-len
});

test( 'dsytf2_rk: 5x5_upper (well-conditioned)', function t() {
	runCase( '5x5_upper', 'upper', 5, [ 4, 0, 0, 0, 0, 1, -3, 0, 0, 0, -2, 1, 5, 0, 0, 0.5, 2, -1, 2, 0, 1.5, 0, 0.5, 1, -4 ] ); // eslint-disable-line max-len
});

test( 'dsytf2_rk: 5x5_pivots_lower (small diagonal forces rook pivots)', function t() {
	runCase( '5x5_pivots_lower', 'lower', 5, [ 0.1, 10, 2, 3, 1, 0, 0.2, 1, -2, 4, 0, 0, 0.3, 5, -1, 0, 0, 0, 0.4, 6, 0, 0, 0, 0, 0.5 ] ); // eslint-disable-line max-len
});

test( 'dsytf2_rk: 5x5_pivots_upper (small diagonal forces rook pivots)', function t() {
	runCase( '5x5_pivots_upper', 'upper', 5, [ 0.1, 0, 0, 0, 0, 10, 0.2, 0, 0, 0, 2, 1, 0.3, 0, 0, 3, -2, 5, 0.4, 0, 1, 4, -1, 6, 0.5 ] ); // eslint-disable-line max-len
});

test( 'dsytf2_rk: 5x5_swap1x1_upper (1x1 pivot with row/col interchange)', function t() {
	runCase( '5x5_swap1x1_upper', 'upper', 5, [ 9, 0, 0, 0, 0, 0.5, 8, 0, 0, 0, 0.1, 0.2, 7, 0, 0, 0.3, 0.4, 0.6, 6, 0, 10, 0.7, 0.8, 0.9, 0.01 ] ); // eslint-disable-line max-len
});

test( 'dsytf2_rk: 5x5_swap1x1_lower (1x1 pivot with row/col interchange)', function t() {
	runCase( '5x5_swap1x1_lower', 'lower', 5, [ 0.01, 0.7, 0.8, 0.9, 10, 0, 6, 0.6, 0.4, 0.3, 0, 0, 7, 0.2, 0.1, 0, 0, 0, 8, 0.5, 0, 0, 0, 0, 9 ] ); // eslint-disable-line max-len
});

test( 'dsytf2_rk: 5x5_rook_upper (rook search with p != k)', function t() {
	runCase( '5x5_rook_upper', 'upper', 5, [ 3, 0, 0, 0, 0, 0.1, 2.5, 0, 0, 0, 0.2, 0.3, 2, 0, 0, 20, 0.4, 0.5, 0.02, 0, 0.6, 0.7, 30, 25, 0.01 ] ); // eslint-disable-line max-len
});

test( 'dsytf2_rk: 5x5_rook_lower (rook search with p != k)', function t() {
	runCase( '5x5_rook_lower', 'lower', 5, [ 0.01, 25, 30, 0.7, 0.6, 0, 0.02, 0.5, 0.4, 20, 0, 0, 2, 0.3, 0.2, 0, 0, 0, 2.5, 0.1, 0, 0, 0, 0, 3 ] ); // eslint-disable-line max-len
});

test( 'dsytf2_rk: 5x5_rook_cycle_lower (rook cycles, p != k first swap)', function t() {
	runCase( '5x5_rook_cycle_lower', 'lower', 5, [ 0.01, 100, 0.5, 0.3, 100, 0, 0.02, 0.4, 0.2, 200, 0, 0, 2, 0.1, 0.05, 0, 0, 0, 3, 0.06, 0, 0, 0, 0, 0.03 ] ); // eslint-disable-line max-len
});

test( 'dsytf2_rk: 5x5_rook_cycle_upper (rook cycles, p != k first swap)', function t() {
	runCase( '5x5_rook_cycle_upper', 'upper', 5, [ 0.03, 0, 0, 0, 0, 0.06, 3, 0, 0, 0, 0.05, 0.1, 2, 0, 0, 200, 0.2, 0.4, 0.02, 0, 100, 0.3, 0.5, 100, 0.01 ] ); // eslint-disable-line max-len
});

test( 'dsytf2_rk: 3x3_singular_lower (info > 0)', function t() {
	runCase( '3x3_singular_lower', 'lower', 3, [ 1, 0, 0, 0, 0, 0, 0, 0, 2 ] );
});

test( 'dsytf2_rk: 3x3_singular_upper (info > 0)', function t() {
	runCase( '3x3_singular_upper', 'upper', 3, [ 1, 0, 0, 0, 0, 0, 0, 0, 2 ] );
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for UPLO = 'U' and 'L' and N up to 12 with
// LDA = N or more, symmetric matrices from eleven families (diagonally
// dominant, zero diagonal, tiny diagonal, log-spread off-diagonals so the rook
// search loops, one row/column of large entries first, in the middle or last,
// one zero row/column, log-uniform, small integers with exact ties, every entry
// below SFMIN, log-uniform around SFMIN, rank one), plus cases found by
// mutating base.js, with the reference outputs A, E, IPIV and INFO
// (`test/fortran/test_dsytf2_rk.f90`). Each case runs twice: column-major with
// the reference's LDA, the unused triangle and the rows past N poisoned with
// NaN, E and IPIV poisoned, and a sentinel tail past every array; the outputs
// must match the reference bit for bit and the poison must survive. Then
// row-major A with padded rows, strided E and IPIV and nonzero offsets, which
// must agree with the first run bit for bit; there the unused triangle holds
// finite poison instead of NaN, so a stray swap through it shows. Every
// poisoned slot holds its own value (a swap of two slots past the matrix, as
// an extent one too long makes, changes them), and each must keep it.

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
* Returns the poison for slot `idx`: a distinct power-of-two multiple of 2^969, exact for every index used here.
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
* Runs one battery case in a given layout and returns its outputs, asserting that every poisoned slot kept its poison.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout (`sA1`, `sA2`, `oA`, `sE`, `oE`, `sP`, `oP`, `pad`, `nanTri`: NaN, rather than finite poison, in the unused triangle)
* @param {string} msg - message
* @returns {Object} outputs (`A` as N*N column-major, `e`, `ipiv`, `info`)
*/
function runBattery( tc, lay, msg ) {
	const N = tc.N;
	const A = new Float64Array( lay.oA + ( lay.sA1 * N ) + ( lay.sA2 * N ) + lay.pad );
	const E = new Float64Array( lay.oE + ( lay.sE * N ) + lay.pad );
	const P = new Int32Array( lay.oP + ( lay.sP * N ) + lay.pad );
	const out = {
		'A': [],
		'e': [],
		'ipiv': []
	};
	const inA = new Set();
	let idx;
	let i;
	let j;
	for ( idx = 0; idx < A.length; idx++ ) {
		A[ idx ] = sentinel( idx );
	}
	for ( idx = 0; idx < E.length; idx++ ) {
		E[ idx ] = sentinel( idx );
	}
	P.fill( IPIV_POISON - 1 );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = lay.oA + ( i * lay.sA1 ) + ( j * lay.sA2 );
			inA.add( idx );
			if ( inTri( tc.uplo, i, j ) ) {
				A[ idx ] = num( tc.A0[ i + ( j * tc.lda ) ] );
			} else {
				A[ idx ] = ( lay.nanTri ) ? NaN : -sentinel( idx );
			}
		}
		E[ lay.oE + ( j * lay.sE ) ] = NaN;
		P[ lay.oP + ( j * lay.sP ) ] = IPIV_POISON;
	}
	out.info = dsytf2rk( ( tc.uplo === 'U' ) ? 'upper' : 'lower', N, A, lay.sA1, lay.sA2, lay.oA, E, lay.sE, lay.oE, P, lay.sP, lay.oP ); // eslint-disable-line max-len
	for ( idx = 0; idx < A.length; idx++ ) {
		if ( !inA.has( idx ) ) {
			assert.ok( A[ idx ] === sentinel( idx ), msg + ': slot ' + idx + ' outside A was written' );
		}
	}
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = lay.oA + ( i * lay.sA1 ) + ( j * lay.sA2 );
			if ( inTri( tc.uplo, i, j ) || lay.nanTri ) {
				out.A.push( A[ idx ] );
			} else {
				assert.ok( A[ idx ] === -sentinel( idx ), msg + ': unused triangle slot ' + idx + ' was written' );
				out.A.push( NaN );
			}
		}
		out.e.push( E[ lay.oE + ( j * lay.sE ) ] );
		out.ipiv.push( P[ lay.oP + ( j * lay.sP ) ] );
	}
	for ( idx = 0; idx < E.length; idx++ ) {
		if ( idx < lay.oE || ( idx - lay.oE ) % lay.sE !== 0 || ( idx - lay.oE ) / lay.sE >= N ) {
			assert.ok( E[ idx ] === sentinel( idx ), msg + ': slot ' + idx + ' outside E was written' );
		}
	}
	for ( idx = 0; idx < P.length; idx++ ) {
		if ( idx < lay.oP || ( idx - lay.oP ) % lay.sP !== 0 || ( idx - lay.oP ) / lay.sP >= N ) {
			assert.equal( P[ idx ], IPIV_POISON - 1, msg + ': slot ' + idx + ' outside IPIV was written' );
		}
	}
	return out;
}

test( 'dsytf2_rk.strided: reference battery (A, E, IPIV, INFO; poisoned storage; sentinels; layout invariance)', function t() {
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
	assert.ok( battery.length > 0, 'battery is not empty' );
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		unit.sA2 = tc.lda;
		strided.sA1 = tc.N + 2;
		base = runBattery( tc, unit, tc.name );
		expected = [];
		for ( j = 0; j < tc.N; j++ ) {
			for ( i = 0; i < tc.N; i++ ) {
				expected.push( ( inTri( tc.uplo, i, j ) ) ? num( tc.A[ i + ( j * tc.lda ) ] ) : NaN );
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

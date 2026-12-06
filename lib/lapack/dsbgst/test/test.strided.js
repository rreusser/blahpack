/* eslint-disable max-len, no-restricted-syntax, max-statements-per-line, require-jsdoc */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsbgst from './../lib/strided.js';


// FIXTURES //

import upperN5Ka2Kb1None from './fixtures/upper_n5_ka2_kb1_none.json' with { type: 'json' };
import lowerN5Ka2Kb1None from './fixtures/lower_n5_ka2_kb1_none.json' with { type: 'json' };
import upperN5Ka2Kb1Vect from './fixtures/upper_n5_ka2_kb1_vect.json' with { type: 'json' };
import lowerN5Ka2Kb1Vect from './fixtures/lower_n5_ka2_kb1_vect.json' with { type: 'json' };
import upperN4Ka1Kb1 from './fixtures/upper_n4_ka1_kb1.json' with { type: 'json' };
import upperN3Ka0Kb0 from './fixtures/upper_n3_ka0_kb0.json' with { type: 'json' };
import upperN8Ka3Kb2Vect from './fixtures/upper_n8_ka3_kb2_vect.json' with { type: 'json' };
import lowerN8Ka3Kb2Vect from './fixtures/lower_n8_ka3_kb2_vect.json' with { type: 'json' };
import battery from './fixtures/battery.json' with { type: 'json' };

const fixtures = {
	'upper_n5_ka2_kb1_none': upperN5Ka2Kb1None,
	'lower_n5_ka2_kb1_none': lowerN5Ka2Kb1None,
	'upper_n5_ka2_kb1_vect': upperN5Ka2Kb1Vect,
	'lower_n5_ka2_kb1_vect': lowerN5Ka2Kb1Vect,
	'upper_n4_ka1_kb1': upperN4Ka1Kb1,
	'upper_n3_ka0_kb0': upperN3Ka0Kb0,
	'upper_n8_ka3_kb2_vect': upperN8Ka3Kb2Vect,
	'lower_n8_ka3_kb2_vect': lowerN8Ka3Kb2Vect
};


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
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' ); // eslint-disable-line max-len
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
* Runs a dsbgst test case from fixture data.
*
* @private
* @param {string} name - fixture case name
* @param {string} vect - 'none' or 'update'
* @param {string} uplo - 'upper' or 'lower'
* @param {integer} N - matrix order
* @param {integer} ka - half-bandwidth of A
* @param {integer} kb - half-bandwidth of B
* @param {integer} ldab - leading dimension of AB
* @param {integer} ldbb - leading dimension of BB
* @param {integer} ldx - leading dimension of X
* @param {number} tol - tolerance for comparison
*/
function runTest( name, vect, uplo, N, ka, kb, ldab, ldbb, ldx, tol ) {

	const tc = fixtures[ name ];

	const AB = new Float64Array( tc.AB_in );
	const BB = new Float64Array( tc.BB );
	const Xm = new Float64Array( N * ldx );
	const WORK = new Float64Array( 2 * N );

	const info = dsbgst( vect, uplo, N, ka, kb, AB, 1, ldab, 0, BB, 1, ldbb, 0, Xm, 1, ldx, 0, WORK, 1, 0 ); // eslint-disable-line max-len

	assert.equal( info, tc.info, 'info' );

	assertArrayClose( AB, tc.AB, tol, 'AB' );

	if ( tc.X ) {
		assertArrayClose( Xm, tc.X, tol, 'X' );
	}
}


// TESTS //

test( 'dsbgst: main export is a function', function t() {
	assert.strictEqual( typeof dsbgst, 'function' );
});

test( 'dsbgst: upper_n5_ka2_kb1_none', function t() {
	runTest( 'upper_n5_ka2_kb1_none', 'none', 'upper', 5, 2, 1, 3, 2, 1, 1e-14 );
});

test( 'dsbgst: lower_n5_ka2_kb1_none', function t() {
	runTest( 'lower_n5_ka2_kb1_none', 'none', 'lower', 5, 2, 1, 3, 2, 1, 1e-14 );
});

test( 'dsbgst: upper_n5_ka2_kb1_vect', function t() {
	runTest( 'upper_n5_ka2_kb1_vect', 'update', 'upper', 5, 2, 1, 3, 2, 5, 1e-14 );
});

test( 'dsbgst: lower_n5_ka2_kb1_vect', function t() {
	runTest( 'lower_n5_ka2_kb1_vect', 'update', 'lower', 5, 2, 1, 3, 2, 5, 1e-14 );
});

test( 'dsbgst: n_zero quick return', function t() {

	const WORK = new Float64Array( 2 );
	const AB = new Float64Array( 2 );
	const BB = new Float64Array( 1 );
	const X = new Float64Array( 1 );
	const info = dsbgst( 'none', 'upper', 0, 1, 0, AB, 1, 2, 0, BB, 1, 1, 0, X, 1, 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dsbgst: upper_n4_ka1_kb1', function t() {
	runTest( 'upper_n4_ka1_kb1', 'none', 'upper', 4, 1, 1, 2, 2, 1, 1e-14 );
});

test( 'dsbgst: upper_n3_ka0_kb0 (diagonal)', function t() {
	runTest( 'upper_n3_ka0_kb0', 'none', 'upper', 3, 0, 0, 1, 1, 1, 1e-14 );
});

test( 'dsbgst: upper_n8_ka3_kb2_vect', function t() {
	runTest( 'upper_n8_ka3_kb2_vect', 'update', 'upper', 8, 3, 2, 4, 3, 8, 1e-12 );
});

test( 'dsbgst: lower_n8_ka3_kb2_vect', function t() {
	runTest( 'lower_n8_ka3_kb2_vect', 'update', 'lower', 8, 3, 2, 4, 3, 8, 1e-12 );
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for every UPLO x VECT, random symmetric band
// A and a symmetric positive definite band B factored by DPBSTF, over (N, KA,
// KB) with KB = 0, KB = KA, KA much larger than KB, and N below, at and well
// above KA + KB (so both phases, the split point M = (N+KB)/2 and every
// rotation sweep are reached), LDAB, LDBB and LDX padded in some cases, and the
// reference outputs AB and X (`test/fortran/test_dsbgst.f90`). The reference
// ran with the unused triangle and padding rows of AB and BB, the padding rows
// of X and all of WORK set to NaN, and left every one of them NaN. Each case
// runs twice: column-major with the reference leading dimensions, the same
// slots NaN and a sentinel tail past every array; AB and X must match the
// reference bit for bit, NaN slots included. Then AB row-major, BB and X with
// a row stride of 2 and padded column strides, and nonzero offsets, with those
// slots set to a finite poison instead, which must agree with the first run bit
// for bit and keep every poisoned slot: a rotation over NaN leaves NaN, so only
// a finite poison shows a write there (the reference, run with the same finite
// poison, leaves it in place and gives the same AB and X bit for bit).

const SENTINEL = 4.9896007738368e+291; // 2^969, half of BIGNUM
const POISON = 1234.5;

/**
* Returns a fixture value as a number (`'NaN'` as NaN).
*
* @private
* @param {*} v - fixture value
* @returns {number} number
*/
function num( v ) {
	return ( v === 'NaN' ) ? NaN : v;
}

/**
* Returns a buffer holding an `ld`-by-`N` column-major matrix in a layout, every slot outside it the sentinel.
*
* @private
* @param {Array} vals - column-major entries
* @param {NonNegativeInteger} ld - rows
* @param {NonNegativeInteger} N - columns
* @param {Object} m - layout (`s1`, `s2`, `o`)
* @param {number} poison - value of the slots the reference leaves NaN
* @returns {Float64Array} buffer
*/
function place( vals, ld, N, m, poison ) {
	const buf = new Float64Array( m.o + ( Math.abs( m.s1 ) * ld ) + ( Math.abs( m.s2 ) * N ) + 3 );
	let i;
	let j;
	buf.fill( SENTINEL );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < ld; i++ ) {
			buf[ m.o + ( i * m.s1 ) + ( j * m.s2 ) ] = ( vals[ i + ( j * ld ) ] === 'NaN' ) ? poison : vals[ i + ( j * ld ) ];
		}
	}
	return buf;
}

/**
* Returns the `ld`-by-`N` matrix of a buffer, column-major, with poisoned slots as NaN, and asserts that every poisoned slot still holds its poison and every other slot the sentinel.
*
* @private
* @param {Float64Array} buf - buffer
* @param {NonNegativeInteger} ld - rows
* @param {NonNegativeInteger} N - columns
* @param {Object} m - layout
* @param {Array} vals0 - input entries, column-major (`'NaN'` marks a poisoned slot)
* @param {number} poison - poison value
* @param {string} msg - message
* @returns {Array} entries
*/
function gather( buf, ld, N, m, vals0, poison, msg ) {
	const inside = new Uint8Array( buf.length );
	const out = [];
	let p;
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < ld; i++ ) {
			p = m.o + ( i * m.s1 ) + ( j * m.s2 );
			inside[ p ] = 1;
			if ( vals0[ i + ( j * ld ) ] === 'NaN' ) {
				assert.ok( Object.is( buf[ p ], poison ), msg + ': unused slot (' + i + ', ' + j + ') was written (' + buf[ p ] + ')' );
				out.push( NaN );
			} else {
				out.push( buf[ p ] );
			}
		}
	}
	for ( p = 0; p < buf.length; p++ ) {
		if ( !inside[ p ] ) {
			assert.ok( buf[ p ] === SENTINEL, msg + ': slot ' + p + ' outside the matrix was written (' + buf[ p ] + ')' );
		}
	}
	return out;
}

/**
* Returns the initial X of a battery case, column-major: `'NaN'` (poisoned) in the padding rows and, for VECT = 'N', everywhere; 0 where DLASET writes.
*
* @private
* @param {Object} tc - test case
* @returns {Array} entries
*/
function xInit( tc ) {
	const out = [];
	let i;
	let j;
	for ( j = 0; j < tc.N; j++ ) {
		for ( i = 0; i < tc.LDX; i++ ) {
			out.push( ( tc.vect === 'V' && i < tc.N ) ? 0 : 'NaN' );
		}
	}
	return out;
}

/**
* Runs one battery case in a given layout and returns AB and X.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout (`A`, `B`, `X`: `s1`, `s2`, `o`; `oW`; `poison`)
* @param {string} msg - message
* @returns {Object} outputs
*/
function runBattery( tc, lay, msg ) {
	const N = tc.N;
	const X0 = xInit( tc );
	const AB = place( tc.AB0, tc.LDAB, N, lay.A, lay.poison );
	const BB = place( tc.BB, tc.LDBB, N, lay.B, lay.poison );
	const X = place( X0, tc.LDX, N, lay.X, lay.poison );
	const WORK = new Float64Array( lay.oW + ( 2 * N ) + 3 ).fill( SENTINEL );
	const BB0 = BB.slice();
	let info;
	let i;
	for ( i = 0; i < 2 * N; i++ ) {
		WORK[ lay.oW + i ] = NaN;
	}
	info = dsbgst( ( tc.vect === 'V' ) ? 'update' : 'none', ( tc.uplo === 'U' ) ? 'upper' : 'lower', N, tc.ka, tc.kb, AB, lay.A.s1, lay.A.s2, lay.A.o, BB, lay.B.s1, lay.B.s2, lay.B.o, X, lay.X.s1, lay.X.s2, lay.X.o, WORK, 1, lay.oW );
	assert.equal( info, tc.info, msg + ': info' );
	assert.deepStrictEqual( BB, BB0, msg + ': BB is unchanged' );
	for ( i = 0; i < WORK.length; i++ ) {
		if ( i < lay.oW || i >= lay.oW + ( 2 * N ) ) {
			assert.ok( WORK[ i ] === SENTINEL, msg + ': slot ' + i + ' outside WORK was written' );
		}
	}
	return {
		'AB': gather( AB, tc.LDAB, N, lay.A, tc.AB0, lay.poison, msg + ': AB' ),
		'X': gather( X, tc.LDX, N, lay.X, X0, lay.poison, msg + ': X' )
	};
}

test( 'dsbgst.strided: reference battery (AB, X; poisoned storage; sentinels; layout invariance)', function t() {
	let strided;
	let other;
	let base;
	let unit;
	let tc;
	let k;
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		unit = {
			'A': { 's1': 1, 's2': tc.LDAB, 'o': 0 },
			'B': { 's1': 1, 's2': tc.LDBB, 'o': 0 },
			'X': { 's1': 1, 's2': tc.LDX, 'o': 0 },
			'oW': 0,
			'poison': NaN
		};
		strided = {
			'A': { 's1': tc.N + 2, 's2': 1, 'o': 3 },
			'B': { 's1': 2, 's2': ( 2 * tc.LDBB ) + 1, 'o': 5 },
			'X': { 's1': 2, 's2': ( 2 * tc.LDX ) + 3, 'o': 4 },
			'oW': 4,
			'poison': POISON
		};
		base = runBattery( tc, unit, tc.name );
		assert.deepStrictEqual( base.AB, tc.AB.map( num ), tc.name + ': AB' );
		if ( tc.vect === 'V' ) {
			assert.deepStrictEqual( base.X, tc.X.map( num ), tc.name + ': X' );
		} else {
			assert.ok( base.X.every( Number.isNaN ), tc.name + ': X is not referenced' );
		}
		other = runBattery( tc, strided, tc.name + ': strided' );
		assert.deepStrictEqual( other, base, tc.name + ': strided layout agrees' );
	}
});

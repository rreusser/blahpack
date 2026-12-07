/* eslint-disable max-len, no-restricted-syntax, max-statements-per-line, require-jsdoc */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zhbgst from './../lib/strided.js';


// FIXTURES //

import lowerN5Ka2Kb1None from './fixtures/lower_n5_ka2_kb1_none.json' with { type: 'json' };
import lowerN5Ka2Kb1Vect from './fixtures/lower_n5_ka2_kb1_vect.json' with { type: 'json' };
import lowerN8Ka3Kb2Vect from './fixtures/lower_n8_ka3_kb2_vect.json' with { type: 'json' };
import upperN3Ka0Kb0 from './fixtures/upper_n3_ka0_kb0.json' with { type: 'json' };
import upperN4Ka1Kb1 from './fixtures/upper_n4_ka1_kb1.json' with { type: 'json' };
import upperN5Ka2Kb1None from './fixtures/upper_n5_ka2_kb1_none.json' with { type: 'json' };
import upperN5Ka2Kb1Vect from './fixtures/upper_n5_ka2_kb1_vect.json' with { type: 'json' };
import upperN8Ka3Kb2Vect from './fixtures/upper_n8_ka3_kb2_vect.json' with { type: 'json' };
import upperN6Ka2Kb2Vect from './fixtures/upper_n6_ka2_kb2_vect.json' with { type: 'json' };
import lowerN6Ka2Kb2Vect from './fixtures/lower_n6_ka2_kb2_vect.json' with { type: 'json' };
import upperN10Ka4Kb1Vect from './fixtures/upper_n10_ka4_kb1_vect.json' with { type: 'json' };
import lowerN10Ka4Kb1Vect from './fixtures/lower_n10_ka4_kb1_vect.json' with { type: 'json' };
import upperN12Ka3Kb3Vect from './fixtures/upper_n12_ka3_kb3_vect.json' with { type: 'json' };
import lowerN12Ka3Kb3Vect from './fixtures/lower_n12_ka3_kb3_vect.json' with { type: 'json' };
import upperN10Ka2Kb2Vect from './fixtures/upper_n10_ka2_kb2_vect.json' with { type: 'json' };
import lowerN10Ka2Kb2Vect from './fixtures/lower_n10_ka2_kb2_vect.json' with { type: 'json' };
import upperN7Ka2Kb2Vect from './fixtures/upper_n7_ka2_kb2_vect.json' with { type: 'json' };
import lowerN7Ka2Kb2Vect from './fixtures/lower_n7_ka2_kb2_vect.json' with { type: 'json' };
import main from './../lib/index.js';
import battery from './fixtures/battery.json' with { type: 'json' };
import signed_zeros from './fixtures/signed_zeros.json' with { type: 'json' };

const fixtures = {
	'upper_n5_ka2_kb1_none': upperN5Ka2Kb1None,
	'lower_n5_ka2_kb1_none': lowerN5Ka2Kb1None,
	'upper_n5_ka2_kb1_vect': upperN5Ka2Kb1Vect,
	'lower_n5_ka2_kb1_vect': lowerN5Ka2Kb1Vect,
	'upper_n4_ka1_kb1': upperN4Ka1Kb1,
	'upper_n3_ka0_kb0': upperN3Ka0Kb0,
	'upper_n8_ka3_kb2_vect': upperN8Ka3Kb2Vect,
	'lower_n8_ka3_kb2_vect': lowerN8Ka3Kb2Vect,
	'upper_n6_ka2_kb2_vect': upperN6Ka2Kb2Vect,
	'lower_n6_ka2_kb2_vect': lowerN6Ka2Kb2Vect,
	'upper_n10_ka4_kb1_vect': upperN10Ka4Kb1Vect,
	'lower_n10_ka4_kb1_vect': lowerN10Ka4Kb1Vect,
	'upper_n12_ka3_kb3_vect': upperN12Ka3Kb3Vect,
	'lower_n12_ka3_kb3_vect': lowerN12Ka3Kb3Vect,
	'upper_n10_ka2_kb2_vect': upperN10Ka2Kb2Vect,
	'lower_n10_ka2_kb2_vect': lowerN10Ka2Kb2Vect,
	'upper_n7_ka2_kb2_vect': upperN7Ka2Kb2Vect,
	'lower_n7_ka2_kb2_vect': lowerN7Ka2Kb2Vect
};


// FUNCTIONS //

function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	// Normwise: entries at rounding level (mathematically zero) differ from
	// the reference by rounding, which only the array's scale can judge
	// (tickets 0133, 0145).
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
* Runs a zhbgst test case from fixture data.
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
	let xv;

	const tc = fixtures[ name ];

	const AB = new Complex128Array( tc.AB_in );
	const BB = new Complex128Array( tc.BB );
	const Xm = new Complex128Array( N * ldx );
	const WORK = new Complex128Array( N );
	const RWORK = new Float64Array( N );

	const info = zhbgst( vect, uplo, N, ka, kb, AB, 1, ldab, 0, BB, 1, ldbb, 0, Xm, 1, ldx, 0, WORK, 1, 0, RWORK, 1, 0 );

	assert.equal( info, tc.info, 'info' );

	const av = new Float64Array( reinterpret( AB, 0 ) );
	assertArrayClose( av, tc.AB, tol, 'AB' );

	if ( tc.X ) {
		xv = new Float64Array( reinterpret( Xm, 0 ) );
		assertArrayClose( xv, tc.X, tol, 'X' );
	}
}


// TESTS //

test( 'zhbgst: main export is a function', function t() {
	assert.strictEqual( typeof zhbgst, 'function' );
});

test( 'zhbgst: upper_n5_ka2_kb1_none', function t() {
	runTest( 'upper_n5_ka2_kb1_none', 'none', 'upper', 5, 2, 1, 3, 2, 1, 1e-13 );
});

test( 'zhbgst: lower_n5_ka2_kb1_none', function t() {
	runTest( 'lower_n5_ka2_kb1_none', 'none', 'lower', 5, 2, 1, 3, 2, 1, 1e-13 );
});

test( 'zhbgst: upper_n5_ka2_kb1_vect', function t() {
	runTest( 'upper_n5_ka2_kb1_vect', 'update', 'upper', 5, 2, 1, 3, 2, 5, 1e-13 );
});

test( 'zhbgst: lower_n5_ka2_kb1_vect', function t() {
	runTest( 'lower_n5_ka2_kb1_vect', 'update', 'lower', 5, 2, 1, 3, 2, 5, 1e-13 );
});

test( 'zhbgst: n_zero quick return', function t() {

	const RWORK = new Float64Array( 1 );
	const WORK = new Complex128Array( 1 );
	const AB = new Complex128Array( 2 );
	const BB = new Complex128Array( 1 );
	const X = new Complex128Array( 1 );

	const info = zhbgst( 'none', 'upper', 0, 1, 0, AB, 1, 2, 0, BB, 1, 1, 0, X, 1, 1, 0, WORK, 1, 0, RWORK, 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'zhbgst: upper_n4_ka1_kb1', function t() {
	runTest( 'upper_n4_ka1_kb1', 'none', 'upper', 4, 1, 1, 2, 2, 1, 1e-13 );
});

test( 'zhbgst: upper_n3_ka0_kb0 (diagonal)', function t() {
	runTest( 'upper_n3_ka0_kb0', 'none', 'upper', 3, 0, 0, 1, 1, 1, 1e-13 );
});

test( 'zhbgst: upper_n8_ka3_kb2_vect', function t() {
	runTest( 'upper_n8_ka3_kb2_vect', 'update', 'upper', 8, 3, 2, 4, 3, 8, 1e-12 );
});

test( 'zhbgst: lower_n8_ka3_kb2_vect', function t() {
	runTest( 'lower_n8_ka3_kb2_vect', 'update', 'lower', 8, 3, 2, 4, 3, 8, 1e-12 );
});

test( 'zhbgst: upper_n6_ka2_kb2_vect (KA == KB)', function t() {
	runTest( 'upper_n6_ka2_kb2_vect', 'update', 'upper', 6, 2, 2, 3, 3, 6, 1e-12 );
});

test( 'zhbgst: lower_n6_ka2_kb2_vect (KA == KB)', function t() {
	runTest( 'lower_n6_ka2_kb2_vect', 'update', 'lower', 6, 2, 2, 3, 3, 6, 1e-12 );
});

test( 'zhbgst: upper_n10_ka4_kb1_vect (wide A, narrow B)', function t() {
	runTest( 'upper_n10_ka4_kb1_vect', 'update', 'upper', 10, 4, 1, 5, 2, 10, 1e-11 );
});

test( 'zhbgst: lower_n10_ka4_kb1_vect (wide A, narrow B)', function t() {
	runTest( 'lower_n10_ka4_kb1_vect', 'update', 'lower', 10, 4, 1, 5, 2, 10, 1e-11 );
});

test( 'zhbgst: upper_n10_ka2_kb2_vect (multiple inner kb-loop iterations)', function t() {
	runTest( 'upper_n10_ka2_kb2_vect', 'update', 'upper', 10, 2, 2, 3, 3, 10, 1e-12 );
});

test( 'zhbgst: lower_n10_ka2_kb2_vect (multiple inner kb-loop iterations)', function t() {
	runTest( 'lower_n10_ka2_kb2_vect', 'update', 'lower', 10, 2, 2, 3, 3, 10, 1e-12 );
});

test( 'zhbgst: upper_n12_ka3_kb3_vect (KA == KB == 3)', function t() {
	runTest( 'upper_n12_ka3_kb3_vect', 'update', 'upper', 12, 3, 3, 4, 4, 12, 1e-12 );
});

test( 'zhbgst: lower_n12_ka3_kb3_vect (KA == KB == 3)', function t() {
	runTest( 'lower_n12_ka3_kb3_vect', 'update', 'lower', 12, 3, 3, 4, 4, 12, 1e-12 );
});

test( 'zhbgst: upper_n7_ka2_kb2_vect (smallest hitting inner kb-loop)', function t() {
	runTest( 'upper_n7_ka2_kb2_vect', 'update', 'upper', 7, 2, 2, 3, 3, 7, 1e-12 );
});

test( 'zhbgst: lower_n7_ka2_kb2_vect (smallest hitting inner kb-loop)', function t() {
	runTest( 'lower_n7_ka2_kb2_vect', 'update', 'lower', 7, 2, 2, 3, 3, 7, 1e-12 );
});

test( 'zhbgst: throws TypeError for invalid uplo (strided)', function t() {
	assert.throws( function throws() {
		zhbgst( 'none', 'invalid', 1, 1, 0, new Complex128Array( 2 ), 1, 2, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'zhbgst: throws RangeError for negative N (strided)', function t() {
	assert.throws( function throws() {
		zhbgst( 'none', 'upper', -1, 1, 0, new Complex128Array( 2 ), 1, 2, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'zhbgst: strided export exists', function t() {
	assert.strictEqual( typeof main, 'function' );
	assert.strictEqual( typeof main.strided, 'function' );
});

test( 'zhbgst: upper_n7_ka2_kb2_vect X matches the reference (bulge AB(1,I-K+KA) is rotated from its old value)', function t() {
	const tc = upperN7Ka2Kb2Vect;
	const AB = new Complex128Array( tc.AB_in );
	const BB = new Complex128Array( tc.BB );
	const Xm = new Complex128Array( 7 * 7 );
	const WORK = new Complex128Array( 7 );
	const RWORK = new Float64Array( 7 );

	const info = zhbgst( 'update', 'upper', 7, 2, 2, AB, 1, 3, 0, BB, 1, 3, 0, Xm, 1, 7, 0, WORK, 1, 0, RWORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	assertArrayClose( new Float64Array( reinterpret( Xm, 0 ) ), tc.X, 1e-13, 'X' );
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for every UPLO x VECT, a random Hermitian band
// A (entries of random modulus and phase; the diagonal is given a nonzero
// imaginary part, which the reference zeroes where it scales a diagonal entry
// and carries through the rank-2 updates elsewhere) and a Hermitian positive
// definite band B factored by ZPBSTF whose diagonal is then given a nonzero
// imaginary part (the reference reads only its real part), over (N, KA, KB)
// with KB = 0, KB = KA, KA much larger than KB, and N below, at and well above
// KA + KB (so both phases, the split point M = (N+KB)/2 and every rotation
// sweep are reached), LDAB, LDBB and LDX padded in some cases, and the
// reference outputs AB and X (`test/fortran/test_zhbgst.f90`). The reference
// ran with the unused triangle and padding rows of AB and BB, the padding rows
// of X and all of WORK and RWORK set to NaN, and left every one of them NaN.
// Each case runs twice: column-major with the reference leading dimensions,
// the same slots NaN and a sentinel tail past every array; AB and X (their
// Float64 views) must match the reference bit for bit, NaN slots included.
// Then AB row-major, BB and X
// with a row stride of 2 and padded column strides, WORK and RWORK at an
// offset (both must be contiguous), and nonzero offsets, with the NaN slots set
// to a finite poison instead, which must agree with the first run bit for bit
// and keep every poisoned slot: a rotation over NaN leaves NaN, so only a
// finite poison shows a write there.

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
* Returns a complex buffer holding an `ld`-by-`N` column-major matrix (interleaved re, im) in a layout, every slot outside it the sentinel.
*
* @private
* @param {Array} vals - column-major interleaved entries
* @param {NonNegativeInteger} ld - rows
* @param {NonNegativeInteger} N - columns
* @param {Object} m - layout (`s1`, `s2`, `o`, in complex elements)
* @param {number} poison - value of the slots the reference leaves NaN
* @returns {Complex128Array} buffer
*/
function place( vals, ld, N, m, poison ) {
	const buf = new Complex128Array( m.o + ( Math.abs( m.s1 ) * ld ) + ( Math.abs( m.s2 ) * N ) + 3 );
	const v = reinterpret( buf, 0 );
	let p;
	let q;
	let i;
	let j;
	v.fill( SENTINEL );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < ld; i++ ) {
			p = 2 * ( m.o + ( i * m.s1 ) + ( j * m.s2 ) );
			q = 2 * ( i + ( j * ld ) );
			v[ p ] = ( vals[ q ] === 'NaN' ) ? poison : vals[ q ];
			v[ p + 1 ] = ( vals[ q + 1 ] === 'NaN' ) ? poison : vals[ q + 1 ];
		}
	}
	return buf;
}

/**
* Returns the `ld`-by-`N` matrix of a complex buffer, column-major interleaved, with poisoned slots as NaN, and asserts that every poisoned slot still holds its poison and every other slot the sentinel.
*
* @private
* @param {Complex128Array} buf - buffer
* @param {NonNegativeInteger} ld - rows
* @param {NonNegativeInteger} N - columns
* @param {Object} m - layout
* @param {Array} vals0 - input entries, column-major interleaved (`'NaN'` marks a poisoned slot)
* @param {number} poison - poison value
* @param {string} msg - message
* @returns {Array} entries
*/
function gather( buf, ld, N, m, vals0, poison, msg ) {
	const v = reinterpret( buf, 0 );
	const inside = new Uint8Array( v.length );
	const out = [];
	let p;
	let q;
	let i;
	let j;
	let k;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < ld; i++ ) {
			p = 2 * ( m.o + ( i * m.s1 ) + ( j * m.s2 ) );
			q = 2 * ( i + ( j * ld ) );
			for ( k = 0; k < 2; k++ ) {
				inside[ p + k ] = 1;
				if ( vals0[ q + k ] === 'NaN' ) {
					assert.ok( Object.is( v[ p + k ], poison ), msg + ': unused slot (' + i + ', ' + j + ', ' + k + ') was written (' + v[ p + k ] + ')' );
					out.push( NaN );
				} else {
					out.push( v[ p + k ] );
				}
			}
		}
	}
	for ( p = 0; p < v.length; p++ ) {
		if ( !inside[ p ] ) {
			assert.ok( v[ p ] === SENTINEL, msg + ': slot ' + p + ' outside the matrix was written (' + v[ p ] + ')' );
		}
	}
	return out;
}

/**
* Returns the initial X of a battery case, column-major interleaved: `'NaN'` (poisoned) in the padding rows and, for VECT = 'N', everywhere; 0 where ZLASET writes.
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
			if ( tc.vect === 'V' && i < tc.N ) {
				out.push( 0, 0 );
			} else {
				out.push( 'NaN', 'NaN' );
			}
		}
	}
	return out;
}

/**
* Runs one battery case in a given layout and returns AB and X.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout (`A`, `B`, `X`: `s1`, `s2`, `o`; `sW`, `oW`; `poison`)
* @param {string} msg - message
* @returns {Object} outputs
*/
function runBattery( tc, lay, msg ) {
	const N = tc.N;
	const X0 = xInit( tc );
	const AB = place( tc.AB0, tc.LDAB, N, lay.A, lay.poison );
	const BB = place( tc.BB, tc.LDBB, N, lay.B, lay.poison );
	const X = place( X0, tc.LDX, N, lay.X, lay.poison );
	const WORK = new Complex128Array( lay.oW + ( lay.sW * N ) + 3 );
	const RWORK = new Float64Array( lay.oW + ( lay.sW * N ) + 3 ).fill( SENTINEL );
	const BB0 = new Float64Array( reinterpret( BB, 0 ) );
	const wv = reinterpret( WORK, 0 );
	let info;
	let i;
	wv.fill( SENTINEL );
	for ( i = 0; i < N; i++ ) {
		wv[ 2 * ( lay.oW + ( i * lay.sW ) ) ] = NaN;
		wv[ ( 2 * ( lay.oW + ( i * lay.sW ) ) ) + 1 ] = NaN;
		RWORK[ lay.oW + ( i * lay.sW ) ] = NaN;
	}
	info = zhbgst( ( tc.vect === 'V' ) ? 'update' : 'none', ( tc.uplo === 'U' ) ? 'upper' : 'lower', N, tc.ka, tc.kb, AB, lay.A.s1, lay.A.s2, lay.A.o, BB, lay.B.s1, lay.B.s2, lay.B.o, X, lay.X.s1, lay.X.s2, lay.X.o, WORK, lay.sW, lay.oW, RWORK, lay.sW, lay.oW );
	assert.equal( info, tc.info, msg + ': info' );
	assert.deepStrictEqual( new Float64Array( reinterpret( BB, 0 ) ), BB0, msg + ': BB is unchanged' );
	for ( i = 0; i < RWORK.length; i++ ) {
		if ( i < lay.oW || i >= lay.oW + ( lay.sW * N ) || ( i - lay.oW ) % lay.sW !== 0 ) {
			assert.ok( RWORK[ i ] === SENTINEL, msg + ': slot ' + i + ' outside RWORK was written' );
			assert.ok( wv[ 2 * i ] === SENTINEL && wv[ ( 2 * i ) + 1 ] === SENTINEL, msg + ': slot ' + i + ' outside WORK was written' );
		}
	}
	return {
		'AB': gather( AB, tc.LDAB, N, lay.A, tc.AB0, lay.poison, msg + ': AB' ),
		'X': gather( X, tc.LDX, N, lay.X, X0, lay.poison, msg + ': X' )
	};
}

test( 'zhbgst.strided: reference battery (AB, X; poisoned storage; sentinels; layout invariance)', function t() {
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
			'sW': 1,
			'oW': 0,
			'poison': NaN
		};
		strided = {
			'A': { 's1': tc.N + 2, 's2': 1, 'o': 3 },
			'B': { 's1': 2, 's2': ( 2 * tc.LDBB ) + 1, 'o': 5 },
			'X': { 's1': 2, 's2': ( 2 * tc.LDX ) + 3, 'o': 4 },
			'sW': 1,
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

test( 'zhbgst: signed zeros at the mixed real/complex operations (reference bits)', function t() {
	// gfortran forms AB/BII, DBLE(AB(KA1,I))*BB, RWORK*T and RWORK*AB as complex operations with ( r, +0 ) (ticket 0152). Real band matrices whose imaginary parts are +0 or -0; BB has a positive diagonal.
	const N = 8;
	const ka = 3;
	const kb = 2;
	const UPLOS = [ [ 'U', 'upper' ], [ 'L', 'lower' ] ];
	const VECTS = [ [ 'N', 'none' ], [ 'V', 'update' ] ];
	let RWORK;
	let WORK;
	let uplo;
	let AB;
	let BB;
	let X;
	const band = function band( k, isB ) {
		const ld = k + 1;
		const M = new Complex128Array( ld * N );
		const v = reinterpret( M, 0 );
		let row;
		let re;
		let lo;
		let hi;
		let p;
		let i;
		let j;
		for ( j = 1; j <= N; j++ ) {
			lo = ( uplo === 'upper' ) ? Math.max( 1, j - k ) : j;
			hi = ( uplo === 'upper' ) ? j : Math.min( N, j + k );
			for ( i = lo; i <= hi; i++ ) {
				row = ( uplo === 'upper' ) ? k + 1 + i - j : 1 + i - j;
				p = 2 * ( ( row - 1 ) + ( ld * ( j - 1 ) ) );
				if ( i === j ) {
					re = ( isB ) ? 1 + ( i % 3 ) : ( ( 5 * i ) % 7 ) - 3;
				} else {
					re = ( ( ( ( 4 * i ) + j + ( ( isB ) ? 1 : 0 ) ) % 7 ) - 3 ) * 0.5;
				}
				v[ p ] = re;
				v[ p + 1 ] = ( ( i + ( 2 * j ) ) % 2 === 0 ) ? -0.0 : 0.0;
			}
		}
		return M;
	};
	for ( const u of UPLOS ) {
		uplo = u[ 1 ];
		for ( const vc of VECTS ) {
			AB = band( ka, false );
			BB = band( kb, true );
			X = new Complex128Array( N * N );
			WORK = new Complex128Array( 2 * N );
			RWORK = new Float64Array( 2 * N );
			zhbgst( vc[ 1 ], uplo, N, ka, kb, AB, 1, ka + 1, 0, BB, 1, kb + 1, 0, X, 1, N, 0, WORK, 1, 0, RWORK, 1, 0 );
			assertReference( reinterpret( AB, 0 ), signed_zeros[ 'AB_' + u[ 0 ] + vc[ 0 ] ], 'AB_' + u[ 0 ] + vc[ 0 ] );
			if ( vc[ 0 ] === 'V' ) {
				assertReference( reinterpret( X, 0 ), signed_zeros[ 'X_' + u[ 0 ] + vc[ 0 ] ], 'X_' + u[ 0 ] + vc[ 0 ] );
			}
		}
	}
});

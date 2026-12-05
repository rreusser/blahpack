/* eslint-disable max-len, no-restricted-syntax, max-statements-per-line, require-jsdoc */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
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

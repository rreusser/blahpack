/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zhpcon from './../lib/strided.js';
import upperWellCond from './fixtures/upper_well_cond.json' with { type: 'json' };
import lowerWellCond from './fixtures/lower_well_cond.json' with { type: 'json' };
import nZero from './fixtures/n_zero.json' with { type: 'json' };
import nOneUpper from './fixtures/n_one_upper.json' with { type: 'json' };
import nOneLower from './fixtures/n_one_lower.json' with { type: 'json' };
import identityUpper from './fixtures/identity_upper.json' with { type: 'json' };
import identityLower from './fixtures/identity_lower.json' with { type: 'json' };
import illCondUpper from './fixtures/ill_cond_upper.json' with { type: 'json' };
import singularUpper from './fixtures/singular_upper.json' with { type: 'json' };
import upper4x4 from './fixtures/4x4_upper.json' with { type: 'json' };
import lower4x4 from './fixtures/4x4_lower.json' with { type: 'json' };
import realDiagUpper from './fixtures/real_diag_upper.json' with { type: 'json' };


// VARIABLES //

// Each case: fixture and the `uplo` passed to ZHPCON in test/fortran/test_zhpcon.f90.
const CASES = [
	[ upperWellCond, 'upper' ],
	[ lowerWellCond, 'lower' ],
	[ nOneUpper, 'upper' ],
	[ nOneLower, 'lower' ],
	[ identityUpper, 'upper' ],
	[ identityLower, 'lower' ],
	[ illCondUpper, 'upper' ],
	[ singularUpper, 'upper' ],
	[ upper4x4, 'upper' ],
	[ lower4x4, 'lower' ],
	[ realDiagUpper, 'upper' ]
];


// FUNCTIONS //

/**
* Asserts that a value is within a relative tolerance of an expected value.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - relative tolerance
* @param {string} msg - message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual ); // eslint-disable-line max-len
}

/**
* Converts Fortran 1-based pivot indices to the 0-based convention.
*
* @private
* @param {Array<integer>} ipiv - Fortran pivot indices
* @returns {Int32Array} 0-based pivot indices
*/
function toIPIV( ipiv ) {
	const out = new Int32Array( ipiv.length );
	let i;
	for ( i = 0; i < ipiv.length; i++ ) {
		out[ i ] = ( ipiv[ i ] > 0 ) ? ipiv[ i ] - 1 : ipiv[ i ];
	}
	return out;
}


// TESTS //

test( 'zhpcon: n_zero fixture', function t() {
	const rcond = new Float64Array( [ 0.5 ] );
	const info = zhpcon( 'upper', 0, new Complex128Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0, 0.0, rcond, new Complex128Array( 0 ), 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, nZero.info, 'info' );
	assert.strictEqual( rcond[ 0 ], nZero.rcond, 'rcond' );
});

test( 'zhpcon: matches reference fixtures (factored AP, IPIV, anorm)', function t() {
	let rcond;
	let info;
	let uplo;
	let tc;
	let AP;
	let N;
	let i;
	for ( i = 0; i < CASES.length; i++ ) {
		tc = CASES[ i ][ 0 ];
		uplo = CASES[ i ][ 1 ];
		AP = new Complex128Array( new Float64Array( tc.AP_factored ) );
		N = tc.ipiv.length;
		rcond = new Float64Array( [ -1.0 ] );
		info = zhpcon( uplo, N, AP, 1, 0, toIPIV( tc.ipiv ), 1, 0, tc.anorm, rcond, new Complex128Array( 2 * N ), 1, 0 ); // eslint-disable-line max-len
		assert.strictEqual( info, tc.info, tc.name + ': info' );
		assertClose( rcond[ 0 ], tc.rcond, 1e-12, tc.name + ': rcond' );
	}
});

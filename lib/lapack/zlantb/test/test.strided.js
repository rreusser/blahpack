/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { format } from '../../../util.js';
import zlantb from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const rawLines = readFileSync( path.join( fixtureDir, 'zlantb.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
const FIXTURES = rawLines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, format( '%s: expected %s, got %s', msg, expected, actual ) );
}

/**
* Returns a fixture by name.
*
* @private
* @param {string} name - case name
* @throws {Error} must be a known fixture
* @returns {Object} fixture record
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < FIXTURES.length; i++ ) {
		if ( FIXTURES[ i ].name === name ) {
			return FIXTURES[ i ];
		}
	}
	throw new Error( format( 'fixture not found: %s', name ) );
}

/**
* Builds a complex band storage Complex128Array from cell entries.
*
* @private
* @param {NonNegativeInteger} ldab - leading dimension (band rows)
* @param {NonNegativeInteger} ncols - columns
* @param {Array} cells - flat list of (row, col, re, im) quadruples (1-indexed)
* @returns {Complex128Array} packed storage
*/
function buildAB( ldab, ncols, cells ) {
	const raw = new Float64Array( 2 * ldab * ncols );
	let idx, i;
	for ( i = 0; i < cells.length; i += 4 ) {
		idx = ( cells[i] - 1 ) + ( ( cells[i+1] - 1 ) * ldab );
		raw[ ( 2 * idx ) ] = cells[i+2];
		raw[ ( 2 * idx ) + 1 ] = cells[i+3];
	}
	return new Complex128Array( raw.buffer );
}


// FIXTURES (matrix data) //

// 4x4 upper, K=2, LDAB=3
const AB_UPPER_K2 = buildAB( 3, 4, [
	3, 1, 1, 2,
	2, 2, 3, 4,
	3, 2, 7, 8,
	1, 3, 5, 6,
	2, 3, 9, 1,
	3, 3, 4, 5,
	1, 4, 2, 3,
	2, 4, 6, 7,
	3, 4, 8, 9
]);
const LDAB_K2 = 3;

// 4x4 lower, K=2, LDAB=3
const AB_LOWER_K2 = buildAB( 3, 4, [
	1, 1, 1, 2,
	2, 1, 3, 4,
	3, 1, 5, 6,
	1, 2, 7, 8,
	2, 2, 9, 1,
	3, 2, 2, 3,
	1, 3, 4, 5,
	2, 3, 6, 7,
	1, 4, 8, 9
]);

// K=0, N=3, LDAB=1
const AB_K0_N3 = buildAB( 1, 3, [
	1, 1, 3, 4,
	1, 2, 1, 1,
	1, 3, 2, 2
]);
const LDAB_K0 = 1;

// 1x1 K=0
const AB_1X1 = buildAB( 1, 1, [ 1, 1, 3, 4 ] );

// K=1 upper, N=3, LDAB=2
const AB_UPPER_K1 = buildAB( 2, 3, [
	2, 1, 1, 1,
	1, 2, 2, 2,
	2, 2, 3, 3,
	1, 3, 4, 4,
	2, 3, 5, 5
]);
const LDAB_K1 = 2;

// K=1 lower, N=3, LDAB=2 (junk diagonal because diag=unit)
const AB_LOWER_K1 = buildAB( 2, 3, [
	1, 1, 99, 99,
	2, 1, 2, 2,
	1, 2, 99, 99,
	2, 2, 4, 4,
	1, 3, 99, 99
]);


// FUNCTIONS //

/**
* Runs a single norm-check fixture.
*
* @private
* @param {string} name - fixture name
* @param {string} norm - norm type
* @param {string} uplo - upper/lower
* @param {string} diag - unit/non-unit
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} K - bandwidth
* @param {Complex128Array} AB - band storage
* @param {NonNegativeInteger} ldab - leading dimension
*/
function runCase( name, norm, uplo, diag, N, K, AB, ldab ) {
	const WORK = new Float64Array( Math.max( N, 1 ) );
	const tc = findCase( name );
	const got = zlantb( norm, uplo, diag, N, K, AB, 1, ldab, 0, WORK, 1, 0 );
	assertClose( got, tc.result, 1e-12, 'zlantb: ' + name );
}


// TESTS //

test( 'zlantb: max_upper_nonunit', function t() {
	runCase( 'max_upper_nonunit', 'max', 'upper', 'non-unit', 4, 2, AB_UPPER_K2, LDAB_K2 );
});

test( 'zlantb: max_upper_unit', function t() {
	runCase( 'max_upper_unit', 'max', 'upper', 'unit', 4, 2, AB_UPPER_K2, LDAB_K2 );
});

test( 'zlantb: one_upper_nonunit', function t() {
	runCase( 'one_upper_nonunit', 'one-norm', 'upper', 'non-unit', 4, 2, AB_UPPER_K2, LDAB_K2 );
});

test( 'zlantb: one_upper_unit', function t() {
	runCase( 'one_upper_unit', 'one-norm', 'upper', 'unit', 4, 2, AB_UPPER_K2, LDAB_K2 );
});

test( 'zlantb: inf_upper_nonunit', function t() {
	runCase( 'inf_upper_nonunit', 'inf-norm', 'upper', 'non-unit', 4, 2, AB_UPPER_K2, LDAB_K2 );
});

test( 'zlantb: inf_upper_unit', function t() {
	runCase( 'inf_upper_unit', 'inf-norm', 'upper', 'unit', 4, 2, AB_UPPER_K2, LDAB_K2 );
});

test( 'zlantb: frob_upper_nonunit', function t() {
	runCase( 'frob_upper_nonunit', 'frobenius', 'upper', 'non-unit', 4, 2, AB_UPPER_K2, LDAB_K2 );
});

test( 'zlantb: frob_upper_unit', function t() {
	runCase( 'frob_upper_unit', 'frobenius', 'upper', 'unit', 4, 2, AB_UPPER_K2, LDAB_K2 );
});

test( 'zlantb: max_lower_nonunit', function t() {
	runCase( 'max_lower_nonunit', 'max', 'lower', 'non-unit', 4, 2, AB_LOWER_K2, LDAB_K2 );
});

test( 'zlantb: max_lower_unit', function t() {
	runCase( 'max_lower_unit', 'max', 'lower', 'unit', 4, 2, AB_LOWER_K2, LDAB_K2 );
});

test( 'zlantb: one_lower_nonunit', function t() {
	runCase( 'one_lower_nonunit', 'one-norm', 'lower', 'non-unit', 4, 2, AB_LOWER_K2, LDAB_K2 );
});

test( 'zlantb: one_lower_unit', function t() {
	runCase( 'one_lower_unit', 'one-norm', 'lower', 'unit', 4, 2, AB_LOWER_K2, LDAB_K2 );
});

test( 'zlantb: inf_lower_nonunit', function t() {
	runCase( 'inf_lower_nonunit', 'inf-norm', 'lower', 'non-unit', 4, 2, AB_LOWER_K2, LDAB_K2 );
});

test( 'zlantb: inf_lower_unit', function t() {
	runCase( 'inf_lower_unit', 'inf-norm', 'lower', 'unit', 4, 2, AB_LOWER_K2, LDAB_K2 );
});

test( 'zlantb: frob_lower_nonunit', function t() {
	runCase( 'frob_lower_nonunit', 'frobenius', 'lower', 'non-unit', 4, 2, AB_LOWER_K2, LDAB_K2 );
});

test( 'zlantb: frob_lower_unit', function t() {
	runCase( 'frob_lower_unit', 'frobenius', 'lower', 'unit', 4, 2, AB_LOWER_K2, LDAB_K2 );
});

test( 'zlantb: n_zero', function t() {
	runCase( 'n_zero', 'max', 'upper', 'non-unit', 0, 2, AB_UPPER_K2, LDAB_K2 );
});

test( 'zlantb: max_k0_nonunit', function t() {
	runCase( 'max_k0_nonunit', 'max', 'upper', 'non-unit', 3, 0, AB_K0_N3, LDAB_K0 );
});

test( 'zlantb: frob_k0_unit', function t() {
	runCase( 'frob_k0_unit', 'frobenius', 'upper', 'unit', 3, 0, AB_K0_N3, LDAB_K0 );
});

test( 'zlantb: frob_1x1', function t() {
	runCase( 'frob_1x1', 'frobenius', 'upper', 'non-unit', 1, 0, AB_1X1, LDAB_K0 );
});

test( 'zlantb: one_k1_upper_nonunit', function t() {
	runCase( 'one_k1_upper_nonunit', 'one-norm', 'upper', 'non-unit', 3, 1, AB_UPPER_K1, LDAB_K1 );
});

test( 'zlantb: inf_k1_lower_unit', function t() {
	runCase( 'inf_k1_lower_unit', 'inf-norm', 'lower', 'unit', 3, 1, AB_LOWER_K1, LDAB_K1 );
});


// COMPLEX MODULUS (ticket 0146) //

// Every stored entry is z0 = 2.6925073999222928e+57 + 1.6816266569090004e+57i. The reference's ABS of a COMPLEX*16 (libm hypot) gives |z0| = 0x4BE02EEB2FBD5E1C, one ulp below the scaled form mx*sqrt(1+(mn/mx)^2); each norm must match the Fortran bit for bit.
const MOD_NORMS = {
	'M': 'max',
	'1': 'one-norm',
	'I': 'inf-norm'
};
const MOD_UPLO = {
	'U': 'upper',
	'L': 'lower'
};
const MOD_DIAG = {
	'N': 'non-unit',
	'U': 'unit'
};

/**
* Returns a complex array whose every element is z0.
*
* @private
* @param {NonNegativeInteger} n - number of elements
* @returns {Complex128Array} array
*/
function modulusFilled( n ) {
	const view = new Float64Array( 2 * n );
	let i;
	for ( i = 0; i < n; i++ ) {
		view[ 2 * i ] = 2.6925073999222928e+57;
		view[ ( 2 * i ) + 1 ] = 1.6816266569090004e+57;
	}
	return new Complex128Array( view.buffer );
}

test( 'zlantb: COMPLEX MODULUS (ticket 0146): each norm, triangle and diagonal matches the reference bit for bit', function t() {
	let name, k, u, d;
	for ( u in MOD_UPLO ) {
		if ( Object.hasOwn( MOD_UPLO, u ) ) {
			for ( d in MOD_DIAG ) {
				if ( Object.hasOwn( MOD_DIAG, d ) ) {
					for ( k in MOD_NORMS ) {
						if ( Object.hasOwn( MOD_NORMS, k ) ) {
							name = 'modulus_' + k + '_' + u + '_' + d;
							assert.ok( Object.is( zlantb( MOD_NORMS[ k ], MOD_UPLO[ u ], MOD_DIAG[ d ], 3, 1, modulusFilled( 6 ), 1, 2, 0, new Float64Array( 4 ), 1, 0 ), findCase( name ).result ), name );
						}
					}
				}
			}
		}
	}
});

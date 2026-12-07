/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { format } from '../../../util.js';
import zlanht from './../lib/strided.js';


// FIXTURES //

const fixtureFile = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'zlanht.jsonl' );
const rawLines = readFileSync( fixtureFile, 'utf8' ).trim().split( '\n' );
const FIXTURES = rawLines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, format( '%s: expected %s, got %s (rel err %s)', msg, expected, actual, relErr ) );
}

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
* Builds a Complex128Array from interleaved real/imag pairs.
*
* @private
* @param {Array<number>} flat - flat array of real/imag pairs
* @returns {Complex128Array} complex array
*/
function buildCArr( flat ) {
	const buf = new Float64Array( flat );
	return new Complex128Array( buf.buffer );
}


// MATRIX DATA (mirrors test/fortran/test_zlanht.f90) //

// D is REAL (Hermitian), e is COMPLEX
const D_N1 = new Float64Array( [ -3.0 ] );
const E_EMPTY = new Complex128Array( 0 );

// N=2: d = [3, -4], e = [(1+2i)]
const D_N2 = new Float64Array( [ 3.0, -4.0 ] );
const E_N2 = buildCArr( [ 1.0, 2.0 ] );

// N=5: d = [2, -4, 6, -1, 3], e = [(1+2i), (-2+3i), (3-1i), (5+4i)]
const D_N5 = new Float64Array( [ 2.0, -4.0, 6.0, -1.0, 3.0 ] );
const E_N5 = buildCArr( [ 1.0, 2.0, -2.0, 3.0, 3.0, -1.0, 5.0, 4.0 ] );

// N=4: d = [10, -20, 30, -40], e = [(5+6i), (7+8i), (9+10i)]
const D_N4 = new Float64Array( [ 10.0, -20.0, 30.0, -40.0 ] );
const E_N4 = buildCArr( [ 5.0, 6.0, 7.0, 8.0, 9.0, 10.0 ] );


// FUNCTIONS //

function runCase( name, norm, N, D, E ) {
	const tc = findCase( name );
	const got = zlanht( norm, N, D, 1, 0, E, 1, 0 );
	assertClose( got, tc.result, 1e-12, 'zlanht: ' + name );
}


// TESTS //

test( 'zlanht: n_zero', function t() {
	runCase( 'n_zero', 'max', 0, new Float64Array( 0 ), E_EMPTY );
});

test( 'zlanht: max_norm_n1', function t() {
	runCase( 'max_norm_n1', 'max', 1, D_N1, E_EMPTY );
});

test( 'zlanht: one_norm_n1', function t() {
	runCase( 'one_norm_n1', 'one-norm', 1, D_N1, E_EMPTY );
});

test( 'zlanht: inf_norm_n1', function t() {
	runCase( 'inf_norm_n1', 'inf-norm', 1, D_N1, E_EMPTY );
});

test( 'zlanht: frob_norm_n1', function t() {
	runCase( 'frob_norm_n1', 'frobenius', 1, D_N1, E_EMPTY );
});

test( 'zlanht: max_norm_n2', function t() {
	runCase( 'max_norm_n2', 'max', 2, D_N2, E_N2 );
});

test( 'zlanht: one_norm_n2', function t() {
	runCase( 'one_norm_n2', 'one-norm', 2, D_N2, E_N2 );
});

test( 'zlanht: inf_norm_n2', function t() {
	runCase( 'inf_norm_n2', 'inf-norm', 2, D_N2, E_N2 );
});

test( 'zlanht: frob_norm_n2', function t() {
	runCase( 'frob_norm_n2', 'frobenius', 2, D_N2, E_N2 );
});

test( 'zlanht: max_norm_5x5', function t() {
	runCase( 'max_norm_5x5', 'max', 5, D_N5, E_N5 );
});

test( 'zlanht: one_norm_O_5x5', function t() {
	runCase( 'one_norm_O_5x5', 'one-norm', 5, D_N5, E_N5 );
});

test( 'zlanht: one_norm_1_5x5', function t() {
	runCase( 'one_norm_1_5x5', 'one-norm', 5, D_N5, E_N5 );
});

test( 'zlanht: inf_norm_5x5', function t() {
	runCase( 'inf_norm_5x5', 'inf-norm', 5, D_N5, E_N5 );
});

test( 'zlanht: frob_norm_5x5', function t() {
	runCase( 'frob_norm_5x5', 'frobenius', 5, D_N5, E_N5 );
});

test( 'zlanht: frob_norm_E_5x5', function t() {
	runCase( 'frob_norm_E_5x5', 'frobenius', 5, D_N5, E_N5 );
});

test( 'zlanht: max_norm_4x4', function t() {
	runCase( 'max_norm_4x4', 'max', 4, D_N4, E_N4 );
});

test( 'zlanht: one_norm_4x4', function t() {
	runCase( 'one_norm_4x4', 'one-norm', 4, D_N4, E_N4 );
});

test( 'zlanht: inf_norm_4x4', function t() {
	runCase( 'inf_norm_4x4', 'inf-norm', 4, D_N4, E_N4 );
});

test( 'zlanht: frob_norm_4x4', function t() {
	runCase( 'frob_norm_4x4', 'frobenius', 4, D_N4, E_N4 );
});


// COMPLEX MODULUS (ticket 0146) //

// Every stored entry is z0 = 2.6925073999222928e+57 + 1.6816266569090004e+57i. The reference's ABS of a COMPLEX*16 (libm hypot) gives |z0| = 0x4BE02EEB2FBD5E1C, one ulp below the scaled form mx*sqrt(1+(mn/mx)^2); each norm must match the Fortran bit for bit.
const MOD_NORMS = {
	'M': 'max',
	'1': 'one-norm',
	'I': 'inf-norm'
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

test( 'zlanht: COMPLEX MODULUS (ticket 0146): each norm matches the reference bit for bit', function t() {
	let name, k;
	for ( k in MOD_NORMS ) {
		if ( Object.hasOwn( MOD_NORMS, k ) ) {
			name = 'modulus_' + k;
			assert.ok( Object.is( zlanht( MOD_NORMS[ k ], 3, new Float64Array( [ 1.0, 1.0, 1.0 ] ), 1, 0, modulusFilled( 3 ), 1, 0 ), findCase( name ).result ), name );
		}
	}
});

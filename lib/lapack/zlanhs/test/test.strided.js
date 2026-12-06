/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { format } from '../../../util.js';
import zlanhs from './../lib/strided.js';


// FIXTURES //

const fixtureFile = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'zlanhs.jsonl' );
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
* Builds a Complex128Array from interleaved [re, im, re, im, ...].
*
* @private
* @param {Array<number>} flat - flat array of real/imag pairs
* @returns {Complex128Array} complex array
*/
function buildCArr( flat ) {
	const buf = new Float64Array( flat );
	return new Complex128Array( buf.buffer );
}


// MATRIX DATA (mirrors test/fortran/test_zlanhs.f90) //

// 3x3 upper Hessenberg, LDA=3, column-major
//   Col1: (1+1i), (4+2i), (0+0i)
//   Col2: (2+0i), (5+1i), (7+3i)
//   Col3: (3+0i), (6+0i), (8+2i)
const A_3X3 = buildCArr([
	1.0, 1.0, 4.0, 2.0, 0.0, 0.0,
	2.0, 0.0, 5.0, 1.0, 7.0, 3.0,
	3.0, 0.0, 6.0, 0.0, 8.0, 2.0
]);


// FUNCTIONS //

function runCase( name, norm, N, A, lda ) {
	const WORK = new Float64Array( Math.max( N, 1 ) );
	const tc = findCase( name );
	const got = zlanhs( norm, N, A, 1, lda, 0, WORK, 1, 0 );
	assertClose( got, tc.result, 1e-12, 'zlanhs: ' + name );
}


// TESTS //

test( 'zlanhs: max_norm', function t() {
	runCase( 'max_norm', 'max', 3, A_3X3, 3 );
});

test( 'zlanhs: one_norm', function t() {
	runCase( 'one_norm', 'one-norm', 3, A_3X3, 3 );
});

test( 'zlanhs: inf_norm', function t() {
	runCase( 'inf_norm', 'inf-norm', 3, A_3X3, 3 );
});

test( 'zlanhs: frob_norm', function t() {
	runCase( 'frob_norm', 'frobenius', 3, A_3X3, 3 );
});

test( 'zlanhs: n_zero', function t() {
	runCase( 'n_zero', 'max', 0, A_3X3, 3 );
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

test( 'zlanhs: COMPLEX MODULUS (ticket 0146): each norm matches the reference bit for bit', function t() {
	let name, k;
	for ( k in MOD_NORMS ) {
		if ( Object.hasOwn( MOD_NORMS, k ) ) {
			name = 'modulus_' + k;
			assert.ok( Object.is( zlanhs( MOD_NORMS[ k ], 3, modulusFilled( 9 ), 1, 3, 0, new Float64Array( 4 ), 1, 0 ), findCase( name ).result ), name );
		}
	}
});

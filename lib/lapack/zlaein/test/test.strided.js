/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { format } from '../../../util.js';
import zlaein from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const rawLines = readFileSync( path.join( fixtureDir, 'zlaein.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
const FIXTURES = rawLines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, format( '%s: expected %s, got %s', msg, expected, actual ) );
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

function viewBuf( cmplxArr ) {
	return new Float64Array( cmplxArr.buffer, cmplxArr.byteOffset, cmplxArr.length * 2 );
}

function buildH( N, entries ) {
	const arr = new Complex128Array( N * N );
	const buf = viewBuf( arr );
	let i, t, idx;
	for ( i = 0; i < entries.length; i++ ) {
		t = entries[ i ];
		idx = ( ( ( t[ 1 ] - 1 ) * N ) + ( t[ 0 ] - 1 ) ) * 2;
		buf[ idx ] = t[ 2 ];
		buf[ idx + 1 ] = t[ 3 ];
	}
	return arr;
}

function buildV( N, entries ) {
	const arr = new Complex128Array( N );
	const buf = viewBuf( arr );
	let i, t;
	for ( i = 0; i < entries.length; i++ ) {
		t = entries[ i ];
		buf[ ( t[ 0 ] - 1 ) * 2 ] = t[ 1 ];
		buf[ ( ( t[ 0 ] - 1 ) * 2 ) + 1 ] = t[ 2 ];
	}
	return arr;
}

const EPS3 = 1.0e-4;
const SMLNUM = 2.2250738585072014e-308 / 2.220446049250313e-16;

function runCase( name, rightv, noinit, N, H, w, vInit ) {
	const v = vInit || new Complex128Array( N );
	const B = new Complex128Array( N * N );
	const RWORK = new Float64Array( N );
	let buf, i;

	const info = zlaein( rightv, noinit, N, H, 1, N, 0, w, v, 1, 0, B, 1, N, 0, RWORK, 1, 0, EPS3, SMLNUM );

	const tc = findCase( name );
	assert.equal( info, tc.info, name + ':info' );

	if ( tc.v ) {
		buf = viewBuf( v );
		for ( i = 0; i < tc.v.length; i++ ) {
			assertClose( buf[ i ], tc.v[ i ], 1e-9, name + '.v[' + i + ']' );
		}
	}
}

function mkH3() {
	return buildH( 3, [
		[ 1, 1, 2.0, 1.0 ], [ 1, 2, 1.0, 0.5 ], [ 1, 3, 0.5, 0.0 ],
		[ 2, 1, 0.1, 0.0 ], [ 2, 2, 3.0, 0.0 ], [ 2, 3, 1.0, -1.0 ],
		[ 3, 2, 0.05, 0.0 ], [ 3, 3, 4.0, -1.0 ]
	]);
}

function mkH4() {
	return buildH( 4, [
		[ 1, 1, 1.0, 0.5 ], [ 1, 2, 0.5, 0.0 ], [ 1, 3, 0.2, 0.1 ], [ 1, 4, 0.1, 0.0 ],
		[ 2, 1, 0.3, 0.0 ], [ 2, 2, 2.0, -0.5 ], [ 2, 3, 0.8, 0.2 ], [ 2, 4, 0.3, 0.1 ],
		[ 3, 2, 0.2, 0.0 ], [ 3, 3, 3.0, 1.0 ], [ 3, 4, 0.7, -0.3 ],
		[ 4, 3, 0.15, 0.0 ], [ 4, 4, 4.0, 0.5 ]
	]);
}

function mkH3Diag() {
	return buildH( 3, [
		[ 1, 1, 1.0, 0.0 ], [ 2, 2, 2.0, 0.0 ], [ 3, 3, 3.0, 0.0 ],
		[ 2, 1, 0.001, 0.0 ], [ 3, 2, 0.001, 0.0 ],
		[ 1, 2, 0.01, 0.0 ], [ 1, 3, 0.01, 0.0 ], [ 2, 3, 0.01, 0.0 ]
	]);
}


// TESTS //

test( 'zlaein: main export is a function', function t() {
	assert.strictEqual( typeof zlaein, 'function', 'is a function' );
});

test( 'zlaein: right_noinit_3x3', function t() {
	runCase( 'right_noinit_3x3', true, true, 3, mkH3(), new Complex128( 3.9, -0.95 ), null );
});

test( 'zlaein: left_noinit_3x3', function t() {
	runCase( 'left_noinit_3x3', false, true, 3, mkH3(), new Complex128( 3.9, -0.95 ), null );
});

test( 'zlaein: right_init_3x3 (with initial vector)', function t() {
	const v = buildV( 3, [ [ 1, 0.1, 0.0 ], [ 2, 0.2, 0.1 ], [ 3, 0.9, -0.2 ] ] );
	runCase( 'right_init_3x3', true, false, 3, mkH3(), new Complex128( 3.9, -0.95 ), v );
});

test( 'zlaein: right_noinit_4x4', function t() {
	runCase( 'right_noinit_4x4', true, true, 4, mkH4(), new Complex128( 3.95, 0.45 ), null );
});

test( 'zlaein: left_noinit_4x4', function t() {
	runCase( 'left_noinit_4x4', false, true, 4, mkH4(), new Complex128( 3.95, 0.45 ), null );
});

test( 'zlaein: right_noinit_2x2', function t() {
	const H = buildH( 2, [
		[ 1, 1, 1.0, 0.5 ], [ 1, 2, 0.7, -0.2 ],
		[ 2, 1, 0.3, 0.0 ], [ 2, 2, 2.5, 0.3 ]
	]);
	runCase( 'right_noinit_2x2', true, true, 2, H, new Complex128( 2.45, 0.28 ), null );
});

test( 'zlaein: right_near_eig_diag (converges)', function t() {
	runCase( 'right_near_eig_diag', true, true, 3, mkH3Diag(), new Complex128( 2.0001, 0.0 ), null );
});

test( 'zlaein: left_near_eig_diag (converges)', function t() {
	runCase( 'left_near_eig_diag', false, true, 3, mkH3Diag(), new Complex128( 2.0001, 0.0 ), null );
});

test( 'zlaein: X = ZLADIV( ... ) uses ZLADIV, not Smith\'s division (bit for bit, right and left)', function t() {
	// For this input ZLADIV and gfortran's `/` differ in the last bit, which reaches V:
	const cases = [ [ 'right_zladiv', true ], [ 'left_zladiv', false ] ];
	let info, tc, H, v, i;
	for ( i = 0; i < cases.length; i++ ) {
		H = buildH( 3, [
			[ 1, 1, 1.94, -1.24 ], [ 2, 1, 0.0, 0.06 ],
			[ 1, 2, -0.81, 0.93 ], [ 2, 2, -1.16, -1.38 ], [ 3, 2, 0.0, 0.02 ],
			[ 1, 3, -0.84, -1.2 ], [ 2, 3, 0.33, -0.85 ], [ 3, 3, 1.24, 0.14 ]
		]);
		v = new Complex128Array( 3 );
		info = zlaein( cases[ i ][ 1 ], true, 3, H, 1, 3, 0, new Complex128( 1.25, 0.14 ), v, 1, 0, new Complex128Array( 9 ), 1, 3, 0, new Float64Array( 3 ), 1, 0, EPS3, SMLNUM ); // eslint-disable-line max-len
		tc = findCase( cases[ i ][ 0 ] );
		assert.equal( info, tc.info, cases[ i ][ 0 ] + ':info' );
		assert.deepStrictEqual( Array.from( viewBuf( v ) ), tc.v, cases[ i ][ 0 ] + ':v' );
	}
});

test( 'zlaein: right vector, rows interchanged at i = 1 (bit for bit)', function t() {
	// |B(1,1)| < |H(2,1)|, so X = ZLADIV( B(1,1), EI ), whose imaginary part is nonzero:
	const H = buildH( 3, [
		[ 1, 1, -1.21, 0.71 ], [ 2, 1, 1.44, 1.24 ],
		[ 1, 2, -0.7, -1.36 ], [ 2, 2, -0.2, 0.21 ], [ 3, 2, 1.87, -1.35 ],
		[ 1, 3, 1.93, 1.93 ], [ 2, 3, 0.14, 1.68 ], [ 3, 3, 0.45, -1.09 ]
	]);
	const tc = findCase( 'right_interchange' );
	const v = new Complex128Array( 3 );
	const info = zlaein( true, true, 3, H, 1, 3, 0, new Complex128( -2.568, 1.711 ), v, 1, 0, new Complex128Array( 9 ), 1, 3, 0, new Float64Array( 3 ), 1, 0, EPS3, SMLNUM ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( viewBuf( v ) ), tc.v, 'v' );
});



// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import ztgex2 from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'ztgex2.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) { return JSON.parse( line ); } );


// FUNCTIONS //

function findCase( name ) {
	return fixture.find( function find( t ) { return t.name === name; } );
}

/**
* Asserts that two arrays agree normwise: each error divided by the array's largest |expected|.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - normwise tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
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
* Creates an NxN identity Complex128Array (column-major).
*
* @private
* @param {integer} N - dimension
* @returns {Complex128Array} identity matrix
*/
function eye( N ) {
	const out = new Complex128Array( N * N );
	const v = reinterpret( out, 0 );
	let i;
	for ( i = 0; i < N; i++ ) {
		v[ 2 * ( i + ( i * N ) ) ] = 1.0;
	}
	return out;
}


// TESTS //

test( 'ztgex2: basic 2x2 swap wantq=T wantz=T', function t() {
	const tc = findCase( 'basic 2x2 swap wantq=T wantz=T' );
	const N = 2;

	// Column-major: [A(1,1), A(2,1), A(1,2), A(2,2)]
	const A = new Complex128Array( [ 1.0, 0.5, 0.0, 0.0, 0.3, 0.1, 2.0, -0.3 ] );
	const B = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.2, -0.1, 0.5, 0.2 ] );
	const Q = eye( N );
	const Z = eye( N );

	// Fortran J1=1 -> JS j1=0
	const info = ztgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0 );

	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
	assert.deepStrictEqual( Array.from( reinterpret( Q, 0 ) ), tc.Q, 'Q' );
	assert.deepStrictEqual( Array.from( reinterpret( Z, 0 ) ), tc.Z, 'Z' );
});

test( 'ztgex2: 4x4 swap at j1=2 wantq=T wantz=T', function t() {
	const tc = findCase( '4x4 swap at j1=2 wantq=T wantz=T' );
	const N = 4;

	// Column-major 4x4
	const A = new Complex128Array([
		3.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		0.5, 0.2, 1.0, -0.5, 0.0, 0.0, 0.0, 0.0,
		0.1, -0.1, 0.4, 0.3, 5.0, 0.0, 0.0, 0.0,
		0.05, 0.02, 0.2, -0.1, 0.6, 0.1, 2.0, 0.8
	]);
	const B = new Complex128Array([
		1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		0.1, 0.1, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		0.05, 0.0, 0.15, -0.05, 1.0, 0.0, 0.0, 0.0,
		0.02, -0.01, 0.08, 0.03, 0.12, 0.04, 1.0, 0.0
	]);
	const Q = eye( N );
	const Z = eye( N );

	// Fortran J1=2 -> JS j1=1
	const info = ztgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 1 );

	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
	assert.deepStrictEqual( Array.from( reinterpret( Q, 0 ) ), tc.Q, 'Q' );
	assert.deepStrictEqual( Array.from( reinterpret( Z, 0 ) ), tc.Z, 'Z' );
});

test( 'ztgex2: 4x4 swap at j1=3 wantq=T wantz=T', function t() {
	const tc = findCase( '4x4 swap at j1=3 wantq=T wantz=T' );
	const N = 4;
	const A = new Complex128Array([
		3.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		0.5, 0.2, 1.0, -0.5, 0.0, 0.0, 0.0, 0.0,
		0.1, -0.1, 0.4, 0.3, 5.0, 0.0, 0.0, 0.0,
		0.05, 0.02, 0.2, -0.1, 0.6, 0.1, 2.0, 0.8
	]);
	const B = new Complex128Array([
		1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		0.1, 0.1, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		0.05, 0.0, 0.15, -0.05, 1.0, 0.0, 0.0, 0.0,
		0.02, -0.01, 0.08, 0.03, 0.12, 0.04, 1.0, 0.0
	]);
	const Q = eye( N );
	const Z = eye( N );

	// Fortran J1=3 -> JS j1=2
	const info = ztgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 2 );

	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
	assert.deepStrictEqual( Array.from( reinterpret( Q, 0 ) ), tc.Q, 'Q' );
	assert.deepStrictEqual( Array.from( reinterpret( Z, 0 ) ), tc.Z, 'Z' );
});

test( 'ztgex2: 3x3 swap at j1=1 wantq=F wantz=F', function t() {
	const tc = findCase( '3x3 swap at j1=1 wantq=F wantz=F' );
	const N = 3;

	// Column-major 3x3
	const A = new Complex128Array([
		2.0, 1.0, 0.0, 0.0, 0.0, 0.0,
		0.5, -0.2, 4.0, -1.0, 0.0, 0.0,
		0.1, 0.1, 0.3, 0.4, 1.0, 0.0
	]);
	const B = new Complex128Array([
		1.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		0.2, 0.1, 1.0, 0.0, 0.0, 0.0,
		0.05, -0.02, 0.1, 0.05, 1.0, 0.0
	]);
	const Q = eye( N );
	const Z = eye( N );

	// Fortran J1=1 -> JS j1=0
	const info = ztgex2( false, false, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0 );

	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
});

test( 'ztgex2: N=1 quick return', function t() {
	const tc = findCase( 'N=1 quick return' );
	const A = new Complex128Array( [ 5.0, 1.0 ] );
	const B = new Complex128Array( [ 1.0, 0.0 ] );
	const Q = new Complex128Array( 1 );
	const Z = new Complex128Array( 1 );

	const info = ztgex2( true, true, 1, A, 1, 1, 0, B, 1, 1, 0, Q, 1, 1, 0, Z, 1, 1, 0, 0 );

	assert.equal( info, tc.info );
});

test( 'ztgex2: 4x4 swap at j1=1 wantq=T wantz=T', function t() {
	const tc = findCase( '4x4 swap at j1=1 wantq=T wantz=T' );
	const N = 4;
	const A = new Complex128Array([
		1.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		0.7, -0.3, 3.0, -1.0, 0.0, 0.0, 0.0, 0.0,
		0.2, 0.1, 0.5, 0.4, 5.0, 0.5, 0.0, 0.0,
		0.15, -0.05, 0.25, 0.1, 0.8, -0.2, 7.0, 0.0
	]);
	const B = new Complex128Array([
		2.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		0.3, 0.2, 1.5, -0.3, 0.0, 0.0, 0.0, 0.0,
		0.1, -0.05, 0.2, 0.1, 3.0, 0.0, 0.0, 0.0,
		0.04, 0.01, 0.06, -0.02, 0.15, 0.08, 0.5, 0.1
	]);
	const Q = eye( N );
	const Z = eye( N );

	// Fortran J1=1 -> JS j1=0
	const info = ztgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0 );

	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
	assert.deepStrictEqual( Array.from( reinterpret( Q, 0 ) ), tc.Q, 'Q' );
	assert.deepStrictEqual( Array.from( reinterpret( Z, 0 ) ), tc.Z, 'Z' );
});

test( 'ztgex2: 3x3 swap at j1=2 wantq=T wantz=F', function t() {
	const tc = findCase( '3x3 swap at j1=2 wantq=T wantz=F' );
	const N = 3;
	const A = new Complex128Array([
		2.0, 1.0, 0.0, 0.0, 0.0, 0.0,
		0.5, -0.2, 4.0, -1.0, 0.0, 0.0,
		0.1, 0.1, 0.3, 0.4, 1.0, 0.0
	]);
	const B = new Complex128Array([
		1.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		0.2, 0.1, 1.0, 0.0, 0.0, 0.0,
		0.05, -0.02, 0.1, 0.05, 1.0, 0.0
	]);
	const Q = eye( N );
	const Z = eye( N );

	// Fortran J1=2 -> JS j1=1
	const info = ztgex2( true, false, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 1 );

	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
	assert.deepStrictEqual( Array.from( reinterpret( Q, 0 ) ), tc.Q, 'Q' );
});

test( 'ztgex2: A at a scale of 2^-600 is swapped like the unscaled pencil (ticket 0142)', function t() {
	// |S(i,j)| and |T(i,j)| must be scaled moduli (Fortran ABS), not
	// sqrt(re^2 + im^2): at 2^-600 every square underflows to 0. Only A is
	// scaled: F = S(2,2)*T(1,1) - T(2,2)*S(1,1) is a product of an A and a B
	// entry, which underflows (in Fortran too) if both are scaled by 2^-600.
	// |S(2,2)|*|T(1,1)| << |S(1,1)|*|T(2,2)| (S(2,2) ~ 1e-8), so the row
	// rotation must be taken from T; with the moduli underflowed both
	// products were 0, it was taken from S, leaving |T(2,1)| ~ 3e-9, and the
	// weak stability test rejected the swap (info = 1).
	const s = Math.pow( 2, -600 );
	const N = 2;
	const a = [ 3.0, -1.0, 0.0, 0.0, 0.7, 0.4, 1.0e-8, 2.0e-8 ];
	const b = [ 1.5, -0.3, 0.0, 0.0, 0.2, -0.1, 2.0, 0.5 ];
	const A1 = new Complex128Array( a );
	const B1 = new Complex128Array( b );
	const Q1 = eye( N );
	const Z1 = eye( N );
	const As = new Complex128Array( a.map( function scale( v ) { return v * s; } ) );
	const Bs = new Complex128Array( b );
	const Qs = eye( N );
	const Zs = eye( N );
	assert.equal( ztgex2( true, true, N, A1, 1, N, 0, B1, 1, N, 0, Q1, 1, N, 0, Z1, 1, N, 0, 0 ), 0, 'unscaled info' );
	assert.equal( ztgex2( true, true, N, As, 1, N, 0, Bs, 1, N, 0, Qs, 1, N, 0, Zs, 1, N, 0, 0 ), 0, 'scaled info' );
	// The scaled run rounds differently from the unscaled one (A is scaled, B is
	// not), so the two agree normwise rather than bit for bit:
	assertArrayClose( Array.from( reinterpret( Qs, 0 ) ), Array.from( reinterpret( Q1, 0 ) ), 1e-15, 'Q' );
	assertArrayClose( Array.from( reinterpret( Zs, 0 ) ), Array.from( reinterpret( Z1, 0 ) ), 1e-15, 'Z' );
	assertArrayClose( Array.from( reinterpret( As, 0 ) ).map( function unscale( v ) { return v / s; } ), Array.from( reinterpret( A1, 0 ) ), 1e-15, 'A' );
	assertArrayClose( Array.from( reinterpret( Bs, 0 ) ), Array.from( reinterpret( B1, 0 ) ), 1e-15, 'B' );
});

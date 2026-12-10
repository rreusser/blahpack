/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlaqps from './../lib/zlaqps.js';
import base from './../lib/base.js';
import { reinterpret } from '../../../util.js';


// TESTS //

test( 'zlaqps is a function', function t() {
	assert.strictEqual( typeof zlaqps, 'function', 'is a function' );
});

test( 'zlaqps has expected arity', function t() {
	assert.strictEqual( zlaqps.length, 20, 'has expected arity' );
});

test( 'zlaqps throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		const kb = new Int32Array( 1 );
		zlaqps( 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), 2, 2, kb, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 2 );
	}, TypeError );
});

test( 'zlaqps throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		const kb = new Int32Array( 1 );
		zlaqps( 'row-major', -1, new Float64Array( 4 ), 2, 2, kb, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 2 );
	}, RangeError );
});

test( 'zlaqps throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		const kb = new Int32Array( 1 );
		zlaqps( 'row-major', new Float64Array( 4 ), -1, 2, 2, kb, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 2 );
	}, RangeError );
});

test( 'zlaqps: M=0 returns kb=0 (column-major)', function t() {
	const kb = new Int32Array( [ 7 ] );
	const JPVT = new Int32Array( [ 0, 1, 2 ] );
	zlaqps( 'column-major', 0, 3, 0, 2, kb, new Complex128Array( 3 ), 1, JPVT, 1, new Complex128Array( 3 ), 1, new Float64Array( 3 ), 1, new Float64Array( 3 ), 1, new Complex128Array( 2 ), 1, new Complex128Array( 6 ), 3 );
	assert.strictEqual( kb[ 0 ], 0, 'kb' );
	assert.deepStrictEqual( Array.from( JPVT ), [ 0, 1, 2 ], 'jpvt' );
});

test( 'zlaqps: LDF is validated against the dimensions of F (N-by-nb)', function t() {
	const kb = new Int32Array( 1 );

	// Column-major: LDF >= max(1,N) = 2 suffices even though M = 4.
	zlaqps( 'column-major', 4, 2, 0, 2, kb, new Complex128Array( 8 ), 4, new Int32Array( [ 1, 2 ] ), 1, new Complex128Array( 2 ), 1, new Float64Array( [ 1, 1 ] ), 1, new Float64Array( [ 1, 1 ] ), 1, new Complex128Array( 2 ), 1, new Complex128Array( 4 ), 2 );
	assert.strictEqual( kb[ 0 ], 2, 'kb' );
	assert.throws( function throws() {
		zlaqps( 'column-major', 4, 2, 0, 2, kb, new Complex128Array( 8 ), 4, new Int32Array( 2 ), 1, new Complex128Array( 2 ), 1, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, new Complex128Array( 2 ), 1, new Complex128Array( 4 ), 1 );
	}, RangeError );

	// Row-major: LDF >= max(1,nb) = 2 suffices even though N = 3.
	zlaqps( 'row-major', 4, 3, 0, 2, kb, new Complex128Array( 12 ), 3, new Int32Array( [ 1, 2, 3 ] ), 1, new Complex128Array( 3 ), 1, new Float64Array( [ 1, 1, 1 ] ), 1, new Float64Array( [ 1, 1, 1 ] ), 1, new Complex128Array( 2 ), 1, new Complex128Array( 6 ), 2 );
	assert.strictEqual( kb[ 0 ], 2, 'kb' );
	assert.throws( function throws() {
		zlaqps( 'row-major', 4, 3, 0, 2, kb, new Complex128Array( 12 ), 3, new Int32Array( 3 ), 1, new Complex128Array( 3 ), 1, new Float64Array( 3 ), 1, new Float64Array( 3 ), 1, new Complex128Array( 2 ), 1, new Complex128Array( 6 ), 1 );
	}, RangeError );
});

test( 'zlaqps: a negative TAU stride with nb < N writes the kb reflectors from the end of an nb-element TAU', function t() {
	const A0 = [ 3.0, 0.5, 1.0, -1.0, -2.0, 0.25, 0.5, 1.0, 1.5, -0.5, 4.0, 1.5, 0.5, -0.75, -1.5, 2.0, 2.0, 0.0, -1.0, 1.0, 2.0, 1.0, 2.5, -0.5, 1.0, 0.75, -0.5, 1.25, 3.5, 0.0, -1.0, 2.0, 0.75, -1.5, 2.0, 0.5, 1.25, 1.0, -2.5, 0.25 ];
	const M = 5;
	const N = 4;
	const nb = 2;
	let i;

	function norms() {
		const v = new Float64Array( N );
		let j;
		for ( j = 0; j < N; j++ ) {
			v[ j ] = Math.hypot.apply( null, A0.slice( 2*M*j, 2*M*(j+1) ) );
		}
		return v;
	}

	// Expected: base.js with strideTAU = 1, offsetTAU = 0...
	const kbe = new Int32Array( 1 );
	const Ae = new Complex128Array( A0 );
	const Je = new Int32Array( [ 0, 1, 2, 3 ] );
	const Te = new Complex128Array( nb );
	const V1e = norms();
	const V2e = norms();
	const AUXVe = new Complex128Array( nb );
	const Fe = new Complex128Array( N*nb );
	base( M, N, 0, nb, kbe, Ae, 1, M, 0, Je, 1, 0, Te, 1, 0, V1e, 1, 0, V2e, 1, 0, AUXVe, 1, 0, Fe, 1, N, 0 );
	assert.strictEqual( kbe[ 0 ], nb, 'kb = nb' );

	// ...equals the wrapper with strideTAU = -1 on a TAU of exactly nb elements:
	const kba = new Int32Array( 1 );
	const Aa = new Complex128Array( A0 );
	const Ja = new Int32Array( [ 0, 1, 2, 3 ] );
	const Ta = new Complex128Array( nb );
	const V1a = norms();
	const V2a = norms();
	const AUXVa = new Complex128Array( nb );
	const Fa = new Complex128Array( N*nb );
	zlaqps( 'column-major', M, N, 0, nb, kba, Aa, M, Ja, 1, Ta, -1, V1a, 1, V2a, 1, AUXVa, 1, Fa, N );

	assert.deepStrictEqual( kba, kbe, 'kb' );
	assert.deepStrictEqual( reinterpret( Aa, 0 ), reinterpret( Ae, 0 ), 'A' );
	assert.deepStrictEqual( Ja, Je, 'JPVT' );
	assert.deepStrictEqual( V1a, V1e, 'VN1' );
	assert.deepStrictEqual( V2a, V2e, 'VN2' );
	assert.deepStrictEqual( reinterpret( AUXVa, 0 ), reinterpret( AUXVe, 0 ), 'AUXV' );
	assert.deepStrictEqual( reinterpret( Fa, 0 ), reinterpret( Fe, 0 ), 'F' );
	const tv = reinterpret( Ta, 0 );
	const te = reinterpret( Te, 0 );
	for ( i = 0; i < nb; i++ ) {
		assert.ok( Object.is( tv[ 2*(nb-1-i) ], te[ 2*i ] ), 're(TAU[' + i + '])' );
		assert.ok( Object.is( tv[ (2*(nb-1-i))+1 ], te[ (2*i)+1 ] ), 'im(TAU[' + i + '])' );
	}
	assert.notStrictEqual( te[ 0 ], 0.0, 'a reflector was computed' );
});

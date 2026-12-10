/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlaqp2 from './../lib/zlaqp2.js';
import base from './../lib/base.js';
import { reinterpret } from '../../../util.js';


// TESTS //

test( 'zlaqp2 is a function', function t() {
	assert.strictEqual( typeof zlaqp2, 'function', 'is a function' );
});

test( 'zlaqp2 has expected arity', function t() {
	assert.strictEqual( zlaqp2.length, 15, 'has expected arity' );
});

test( 'zlaqp2 throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		zlaqp2( 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'zlaqp2 throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		zlaqp2( 'row-major', -1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'zlaqp2 throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zlaqp2( 'row-major', new Float64Array( 4 ), -1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'zlaqp2: a negative TAU stride with M < N writes the min(M,N) reflectors (TAU has min(M,N) elements)', function t() {
	const A0 = [ 3.0, 0.5, 1.0, -1.0, -2.0, 0.25, 4.0, 1.5, 0.5, -0.75, -1.5, 2.0, 2.0, 1.0, 2.5, -0.5 ];
	const M = 2;
	const N = 4;
	const K = Math.min( M, N );
	let i;

	function norms() {
		const v = new Float64Array( N );
		let j;
		for ( j = 0; j < N; j++ ) {
			v[ j ] = Math.hypot( A0[ 4*j ], A0[ (4*j)+1 ], A0[ (4*j)+2 ], A0[ (4*j)+3 ] );
		}
		return v;
	}

	// Expected: base.js with strideTAU = 1, offsetTAU = 0...
	const Ae = new Complex128Array( A0 );
	const Je = new Int32Array( [ 0, 1, 2, 3 ] );
	const Te = new Complex128Array( K );
	const V1e = norms();
	const V2e = norms();
	base( M, N, 0, Ae, 1, M, 0, Je, 1, 0, Te, 1, 0, V1e, 1, 0, V2e, 1, 0, new Complex128Array( N ), 1, 0 );

	// ...equals the wrapper with strideTAU = -1 on a TAU of exactly min(M,N) elements:
	const Aa = new Complex128Array( A0 );
	const Ja = new Int32Array( [ 0, 1, 2, 3 ] );
	const Ta = new Complex128Array( K );
	const V1a = norms();
	const V2a = norms();
	zlaqp2( 'column-major', M, N, 0, Aa, M, Ja, 1, Ta, -1, V1a, 1, V2a, 1, new Complex128Array( N ) );

	assert.deepStrictEqual( reinterpret( Aa, 0 ), reinterpret( Ae, 0 ), 'A' );
	assert.deepStrictEqual( Ja, Je, 'JPVT' );
	assert.deepStrictEqual( V1a, V1e, 'VN1' );
	assert.deepStrictEqual( V2a, V2e, 'VN2' );
	const tv = reinterpret( Ta, 0 );
	const te = reinterpret( Te, 0 );
	for ( i = 0; i < K; i++ ) {
		assert.ok( Object.is( tv[ 2*(K-1-i) ], te[ 2*i ] ), 're(TAU[' + i + '])' );
		assert.ok( Object.is( tv[ (2*(K-1-i))+1 ], te[ (2*i)+1 ] ), 'im(TAU[' + i + '])' );
	}
	assert.notStrictEqual( te[ 0 ], 0.0, 'a reflector was computed' );
});

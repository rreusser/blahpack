/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlaqp2 from './../lib/dlaqp2.js';
import base from './../lib/base.js';


// TESTS //

test( 'dlaqp2 is a function', function t() {
	assert.strictEqual( typeof dlaqp2, 'function', 'is a function' );
});

test( 'dlaqp2 has expected arity', function t() {
	assert.strictEqual( dlaqp2.length, 15, 'has expected arity' );
});

test( 'dlaqp2 throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		dlaqp2( 'column-major', -1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dlaqp2 throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dlaqp2( 'column-major', new Float64Array( 4 ), -1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dlaqp2: a negative TAU stride with M < N writes the min(M,N) reflectors (TAU has min(M,N) elements)', function t() {
	const A0 = [ 3.0, 1.0, -2.0, 4.0, 0.5, -1.5, 2.0, 2.5 ];
	const M = 2;
	const N = 4;
	const K = Math.min( M, N );
	let i;

	function norms() {
		const v = new Float64Array( N );
		let j;
		for ( j = 0; j < N; j++ ) {
			v[ j ] = Math.hypot( A0[ j*M ], A0[ (j*M)+1 ] );
		}
		return v;
	}

	// Expected: base.js with strideTAU = 1, offsetTAU = 0...
	const Ae = new Float64Array( A0 );
	const Je = new Int32Array( [ 0, 1, 2, 3 ] );
	const Te = new Float64Array( K );
	const V1e = norms();
	const V2e = norms();
	base( M, N, 0, Ae, 1, M, 0, Je, 1, 0, Te, 1, 0, V1e, 1, 0, V2e, 1, 0, new Float64Array( N ), 1, 0 );

	// ...equals the wrapper with strideTAU = -1 on a TAU of exactly min(M,N) elements:
	const Aa = new Float64Array( A0 );
	const Ja = new Int32Array( [ 0, 1, 2, 3 ] );
	const Ta = new Float64Array( K );
	const V1a = norms();
	const V2a = norms();
	dlaqp2( 'column-major', M, N, 0, Aa, M, Ja, 1, Ta, -1, V1a, 1, V2a, 1, new Float64Array( N ) );

	assert.deepStrictEqual( Aa, Ae, 'A' );
	assert.deepStrictEqual( Ja, Je, 'JPVT' );
	assert.deepStrictEqual( V1a, V1e, 'VN1' );
	assert.deepStrictEqual( V2a, V2e, 'VN2' );
	for ( i = 0; i < K; i++ ) {
		assert.ok( Object.is( Ta[ K-1-i ], Te[ i ] ), 'TAU[' + i + ']' );
	}
	assert.notStrictEqual( Te[ 0 ], 0.0, 'a reflector was computed' );
});

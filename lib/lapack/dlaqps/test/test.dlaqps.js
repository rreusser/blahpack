/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlaqps from './../lib/dlaqps.js';
import base from './../lib/base.js';


// TESTS //

test( 'dlaqps is a function', function t() {
	assert.strictEqual( typeof dlaqps, 'function', 'is a function' );
});

test( 'dlaqps has expected arity', function t() {
	assert.strictEqual( dlaqps.length, 20, 'has expected arity' );
});

test( 'dlaqps throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		const kb = new Int32Array( 1 );
		dlaqps( 'column-major', -1, new Float64Array( 4 ), 2, 2, kb, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 2 );
	}, RangeError );
});

test( 'dlaqps throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		const kb = new Int32Array( 1 );
		dlaqps( 'column-major', new Float64Array( 4 ), -1, 2, 2, kb, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 2 );
	}, RangeError );
});

test( 'dlaqps: leading-dimension bounds follow the array extents (ticket 0087)', function t() {
	// F is N by NB (DLAQPS: LDF >= max(1,N)), not M by NB.
	function F() {
		return new Float64Array( 1024 );
	}
	function I() {
		return new Int32Array( 1024 );
	}
	function call( order, ld ) {
		const L = { 'LDA': 16, 'LDF': 16 };
		Object.assign( L, ld );
		return dlaqps( order, 6, 4, 0, 2, new Int32Array( 1 ), F(), L.LDA, I(), 1, F(), 1, F(), 1, F(), 1, F(), 1, F(), L.LDF );
	}
	assert.doesNotThrow( function ok() {
		call( 'column-major', { 'LDF': 4 } );
	}, 'column-major LDF = 4 is accepted' );
	assert.throws( function bad() {
		call( 'column-major', { 'LDF': 3 } );
	}, RangeError, 'column-major LDF = 3 is rejected' );
	assert.doesNotThrow( function ok() {
		call( 'row-major', { 'LDF': 2 } );
	}, 'row-major LDF = 2 is accepted' );
	assert.throws( function bad() {
		call( 'row-major', { 'LDF': 1 } );
	}, RangeError, 'row-major LDF = 1 is rejected' );
});

test( 'dlaqps: a negative TAU stride with nb < N writes the kb reflectors from the end of an nb-element TAU', function t() {
	const A0 = [ 3.0, 1.0, -2.0, 0.5, 1.5, 4.0, 0.5, -1.5, 2.0, -1.0, 2.0, 2.5, 1.0, -0.5, 3.5, -1.0, 0.75, 2.0, 1.25, -2.5 ];
	const M = 5;
	const N = 4;
	const nb = 2;
	let i;

	function norms() {
		const v = new Float64Array( N );
		let j;
		for ( j = 0; j < N; j++ ) {
			v[ j ] = Math.hypot( A0[ j*M ], A0[ (j*M)+1 ], A0[ (j*M)+2 ], A0[ (j*M)+3 ], A0[ (j*M)+4 ] );
		}
		return v;
	}

	// Expected: base.js with strideTAU = 1, offsetTAU = 0...
	const kbe = new Int32Array( 1 );
	const Ae = new Float64Array( A0 );
	const Je = new Int32Array( [ 0, 1, 2, 3 ] );
	const Te = new Float64Array( nb );
	const V1e = norms();
	const V2e = norms();
	const AUXVe = new Float64Array( nb );
	const Fe = new Float64Array( N*nb );
	base( M, N, 0, nb, kbe, Ae, 1, M, 0, Je, 1, 0, Te, 1, 0, V1e, 1, 0, V2e, 1, 0, AUXVe, 1, 0, Fe, 1, N, 0 );
	assert.strictEqual( kbe[ 0 ], nb, 'kb = nb' );

	// ...equals the wrapper with strideTAU = -1 on a TAU of exactly nb elements:
	const kba = new Int32Array( 1 );
	const Aa = new Float64Array( A0 );
	const Ja = new Int32Array( [ 0, 1, 2, 3 ] );
	const Ta = new Float64Array( nb );
	const V1a = norms();
	const V2a = norms();
	const AUXVa = new Float64Array( nb );
	const Fa = new Float64Array( N*nb );
	dlaqps( 'column-major', M, N, 0, nb, kba, Aa, M, Ja, 1, Ta, -1, V1a, 1, V2a, 1, AUXVa, 1, Fa, N );

	assert.deepStrictEqual( kba, kbe, 'kb' );
	assert.deepStrictEqual( Aa, Ae, 'A' );
	assert.deepStrictEqual( Ja, Je, 'JPVT' );
	assert.deepStrictEqual( V1a, V1e, 'VN1' );
	assert.deepStrictEqual( V2a, V2e, 'VN2' );
	assert.deepStrictEqual( AUXVa, AUXVe, 'AUXV' );
	assert.deepStrictEqual( Fa, Fe, 'F' );
	for ( i = 0; i < nb; i++ ) {
		assert.ok( Object.is( Ta[ nb-1-i ], Te[ i ] ), 'TAU[' + i + ']' );
	}
	assert.notStrictEqual( Te[ 0 ], 0.0, 'a reflector was computed' );
});

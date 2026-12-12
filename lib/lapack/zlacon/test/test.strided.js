/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlacon from './../lib/strided.js';


// FIXTURES //

// Cases of test/fixtures/zlacon.jsonl (test/fortran/test_zlacon.f90): the estimate EST and the number of products the reverse-communication loop requested.
const FIXTURES = ( function load() {
	const out = {};
	const lines = readFileSync( path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'zlacon.jsonl' ), 'utf8' ).trim().split( '\n' );
	let c;
	let i;
	for ( i = 0; i < lines.length; i++ ) {
		c = JSON.parse( lines[ i ] );
		out[ c.name ] = c;
	}
	return out;
})();


// HELPERS //

// A is a flat row-major matrix with N*N complex entries laid out as [re,im,re,im,...]

// Of length 2*N*N. Multiply A * x where x is similarly laid out.
function applyA( A, x, y, N ) {
	let i, j, sr, si, ar, ai, xr, xi;
	for ( i = 0; i < N; i++ ) {
		sr = 0.0;
		si = 0.0;
		for ( j = 0; j < N; j++ ) {
			ar = A[ ((i * N) + j) * 2 ];
			ai = A[ (((i * N) + j) * 2) + 1 ];
			xr = x[ j * 2 ];
			xi = x[ (j * 2) + 1 ];
			sr += (ar * xr) - (ai * xi);
			si += (ar * xi) + (ai * xr);
		}
		y[ i * 2 ] = sr;
		y[ (i * 2) + 1 ] = si;
	}
}

// A^H * x — conjugate transpose
function applyAH( A, x, y, N ) {
	let i, j, sr, si, ar, ai, xr, xi;
	for ( i = 0; i < N; i++ ) {
		sr = 0.0;
		si = 0.0;
		for ( j = 0; j < N; j++ ) {
			// Conjugate of A[j,i]
			ar = A[ ((j * N) + i) * 2 ];
			ai = -A[ (((j * N) + i) * 2) + 1 ];
			xr = x[ j * 2 ];
			xi = x[ (j * 2) + 1 ];
			sr += (ar * xr) - (ai * xi);
			si += (ar * xi) + (ai * xr);
		}
		y[ i * 2 ] = sr;
		y[ (i * 2) + 1 ] = si;
	}
}

function makeComplex128Array( N ) {
	return new Complex128Array( N );
}

function reinterpret( arr ) {
	// Float64Array view over the underlying buffer
	return new Float64Array( arr.buffer, arr.byteOffset, arr.length * 2 );
}

function drive( N, A, V, X, EST, KASE ) {
	const xv = reinterpret( X );
	const tmp = new Float64Array( N * 2 );
	let iters = 0;
	let i;
	while ( true ) {
		zlacon( N, V, 1, 0, X, 1, 0, EST, KASE );
		if ( KASE[ 0 ] === 0 ) {
			break;
		}
		iters += 1;
		if ( KASE[ 0 ] === 1 ) {
			applyA( A, xv, tmp, N );
		} else {
			applyAH( A, xv, tmp, N );
		}
		for ( i = 0; i < N * 2; i++ ) {
			xv[ i ] = tmp[ i ];
		}
		if ( iters > 100 ) {
			throw new Error( 'iter cap exceeded' );
		}
	}
	return iters;
}

// Row-major N*N interleaved matrix from 1-based Fortran entries [ i, j, re, im ].
function fromEntries( N, entries ) {
	const A = new Float64Array( 2 * N * N );
	let k;
	let e;
	for ( k = 0; k < entries.length; k++ ) {
		e = entries[ k ];
		A[ ( ( ( e[ 0 ] - 1 ) * N ) + ( e[ 1 ] - 1 ) ) * 2 ] = e[ 2 ];
		A[ ( ( ( ( e[ 0 ] - 1 ) * N ) + ( e[ 1 ] - 1 ) ) * 2 ) + 1 ] = e[ 3 ];
	}
	return A;
}

// Runs the reverse-communication loop of test_zlacon.f90 on A and checks EST (bit for bit) and the iteration count against the fixture case.
function checkCase( name, N, entries ) {
	const tc = FIXTURES[ name ];
	const A = fromEntries( N, entries );
	const V = new Complex128Array( N );
	const X = new Complex128Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const iters = drive( N, A, V, X, EST, KASE );
	assert.strictEqual( KASE[ 0 ], 0, 'kase' );
	assert.strictEqual( iters, tc.iterations, 'iterations' );
	assert.strictEqual( EST[ 0 ], tc.est, 'est' );
}

function close( got, expected, tol ) {
	return Math.abs( got - expected ) <= tol * ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
}


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof zlacon, 'function', 'main export is a function' );
});

test( 'zlacon: identity_3x3', function t() {
	checkCase( 'identity_3x3', 3, [ [ 1, 1, 1.0, 0.0 ], [ 2, 2, 1.0, 0.0 ], [ 3, 3, 1.0, 0.0 ] ] );
});

test( 'zlacon: complex_1x1', function t() {
	checkCase( 'complex_1x1', 1, [ [ 1, 1, 3.0, 4.0 ] ] );
});

test( 'zlacon: complex_diag_4x4', function t() {
	checkCase( 'complex_diag_4x4', 4, [ [ 1, 1, 1.0, 2.0 ], [ 2, 2, 3.0, 4.0 ], [ 3, 3, 0.0, 1.0 ], [ 4, 4, 2.0, 0.0 ] ] );
});

test( 'zlacon: dense_3x3', function t() {
	checkCase( 'dense_3x3', 3, [
		[ 1, 1, 1.0, 1.0 ],
		[ 1, 2, 2.0, -1.0 ],
		[ 2, 2, 3.0, 2.0 ],
		[ 2, 3, -1.0, 1.0 ],
		[ 3, 1, 4.0, -3.0 ],
		[ 3, 3, 2.0, 1.0 ]
	]);
});

test( 'zlacon: upper_tri_5x5', function t() {
	checkCase( 'upper_tri_5x5', 5, [
		[ 1, 1, 2.0, 1.0 ],
		[ 1, 2, 1.0, 0.0 ],
		[ 2, 2, 3.0, -1.0 ],
		[ 1, 3, 0.0, 1.0 ],
		[ 2, 3, 2.0, 0.0 ],
		[ 3, 3, 1.0, 1.0 ],
		[ 1, 4, 1.0, 1.0 ],
		[ 3, 4, 1.0, -1.0 ],
		[ 4, 4, 4.0, 0.0 ],
		[ 2, 5, 1.0, 2.0 ],
		[ 4, 5, 2.0, 1.0 ],
		[ 5, 5, 1.0, -2.0 ]
	]);
});

test( 'zlacon: throws RangeError for negative N', function t() {
	const V = makeComplex128Array( 1 );
	const X = makeComplex128Array( 1 );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	assert.throws( function throws() {
		zlacon( -1, V, 1, 0, X, 1, 0, EST, KASE );
	}, RangeError );
});

test( 'zlacon: N=1 quick return', function t() {
	const N = 1;

	// A = [3+4i] (|.|=5)
	const A = [ 3.0, 4.0 ];
	const V = makeComplex128Array( N );
	const X = makeComplex128Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	drive( N, A, V, X, EST, KASE );
	assert.ok( close( EST[ 0 ], 5.0, 1e-12 ), 'est = |3+4i| = 5' );
});

test( 'zlacon: identity 3x3 (real)', function t() {
	const N = 3;
	const A = new Float64Array( 2 * N * N );
	A[ 0 ] = 1.0; // (0,0)
	A[ 8 ] = 1.0; // (1,1) at index (1*3+1)*2 = 8
	A[ 16 ] = 1.0; // (2,2) at index (2*3+2)*2 = 16
	const V = makeComplex128Array( N );
	const X = makeComplex128Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	drive( N, A, V, X, EST, KASE );
	assert.ok( close( EST[ 0 ], 1.0, 1e-9 ) );
});

test( 'zlacon: complex diagonal 4x4', function t() {
	const N = 4;
	const A = new Float64Array( 2 * N * N );

	// Set diagonal values: 1, 2i, 3, 4i (magnitudes 1, 2, 3, 4)
	A[ 0 ] = 1.0; A[ 1 ] = 0.0;
	A[ ((1 * N) + 1) * 2 ] = 0.0; A[ (((1 * N) + 1) * 2) + 1 ] = 2.0;
	A[ ((2 * N) + 2) * 2 ] = 3.0; A[ (((2 * N) + 2) * 2) + 1 ] = 0.0;
	A[ ((3 * N) + 3) * 2 ] = 0.0; A[ (((3 * N) + 3) * 2) + 1 ] = 4.0;
	const V = makeComplex128Array( N );
	const X = makeComplex128Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	drive( N, A, V, X, EST, KASE );
	assert.ok( EST[ 0 ] > 0.0 && EST[ 0 ] <= 4.0 + 1e-9 );
});

test( 'zlacon: dense 3x3 complex', function t() {
	const N = 3;
	const A = new Float64Array( 2 * N * N );
	let i;
	for ( i = 0; i < N * N; i++ ) {
		A[ i * 2 ] = 1.0 + i;
		A[ (i * 2) + 1 ] = 0.5 * (i + 1);
	}
	const V = makeComplex128Array( N );
	const X = makeComplex128Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	drive( N, A, V, X, EST, KASE );
	assert.ok( EST[ 0 ] > 0.0 );
});

test( 'zlacon: upper triangular 5x5 complex', function t() {
	const N = 5;
	const A = new Float64Array( 2 * N * N );
	let i, j;
	for ( i = 0; i < N; i++ ) {
		for ( j = i; j < N; j++ ) {
			A[ ((i * N) + j) * 2 ] = 1.0;
			A[ (((i * N) + j) * 2) + 1 ] = 0.5;
		}
	}
	const V = makeComplex128Array( N );
	const X = makeComplex128Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	drive( N, A, V, X, EST, KASE );
	assert.ok( EST[ 0 ] > 0.0 );
});

test( 'zlacon: zero matrix (covers absxi <= SAFMIN branch)', function t() {
	const N = 3;
	const A = new Float64Array( 2 * N * N );
	const V = makeComplex128Array( N );
	const X = makeComplex128Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	drive( N, A, V, X, EST, KASE );
	assert.ok( close( EST[ 0 ], 0.0, 1e-12 ) );
});

test( 'zlacon: all-ones matrix (sign cycling path)', function t() {
	const N = 4;
	const A = new Float64Array( 2 * N * N );
	let i;
	for ( i = 0; i < N * N; i++ ) {
		A[ i * 2 ] = 1.0;
	}
	const V = makeComplex128Array( N );
	const X = makeComplex128Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	drive( N, A, V, X, EST, KASE );
	assert.ok( EST[ 0 ] > 0.0 );
});

test( 'zlacon: hilbert-like 6x6 complex', function t() {
	const N = 6;
	const A = new Float64Array( 2 * N * N );
	let i, j;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			A[ ((i * N) + j) * 2 ] = 1.0 / ( i + j + 1 );
			A[ (((i * N) + j) * 2) + 1 ] = 0.1 / ( i + j + 1 );
		}
	}
	const V = makeComplex128Array( N );
	const X = makeComplex128Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	drive( N, A, V, X, EST, KASE );
	assert.ok( EST[ 0 ] > 0.0 );
});

test( 'zlacon: structured matrix to drive case-3 cycling/EST<=estold path', function t() {
	const N = 5;
	const A = new Float64Array( 2 * N * N );
	let i, j;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			A[ ((i * N) + j) * 2 ] = 1.0 + ( ((i * 3) + (j * 5)) % 4 );
			A[ (((i * N) + j) * 2) + 1 ] = 0.0;
		}
	}
	const V = makeComplex128Array( N );
	const X = makeComplex128Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	drive( N, A, V, X, EST, KASE );
	assert.ok( EST[ 0 ] > 0.0 );
});

// State-driving helper for zlacon (module-level JUMP)
function setJumpZ( N, target ) {
	const V = makeComplex128Array( N );
	const X = makeComplex128Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const xv = reinterpret( X );
	let i;

	zlacon( N, V, 1, 0, X, 1, 0, EST, KASE );
	if ( target === 1 ) {
		return { 'V': V, 'X': X, 'EST': EST, 'KASE': KASE, 'xv': xv };
	}
	for ( i = 0; i < N; i++ ) {
		xv[ i * 2 ] = 1.0;
		xv[ (i * 2) + 1 ] = 0.0;
	}
	zlacon( N, V, 1, 0, X, 1, 0, EST, KASE );
	if ( target === 2 ) {
		return { 'V': V, 'X': X, 'EST': EST, 'KASE': KASE, 'xv': xv };
	}
	for ( i = 0; i < N; i++ ) {
		xv[ i * 2 ] = 0.5;
		xv[ (i * 2) + 1 ] = 0.0;
	}
	xv[ 0 ] = 1.0;
	zlacon( N, V, 1, 0, X, 1, 0, EST, KASE );
	if ( target === 3 ) {
		return { 'V': V, 'X': X, 'EST': EST, 'KASE': KASE, 'xv': xv };
	}
	throw new Error( 'unsupported target' );
}

test( 'zlacon: case-3 EST > estold drives JUMP=4', function t() {
	const N = 4;
	const ctx = setJumpZ( N, 3 );
	let i;
	for ( i = 0; i < N; i++ ) {
		ctx.xv[ i * 2 ] = 100.0;
		ctx.xv[ (i * 2) + 1 ] = 0.0;
	}
	ctx.EST[ 0 ] = 0.001;
	zlacon( N, ctx.V, 1, 0, ctx.X, 1, 0, ctx.EST, ctx.KASE );

	// Should now be JUMP=4, KASE=2
	assert.strictEqual( ctx.KASE[ 0 ], 2 );

	// Now drive case 4 with non-matching jlast/J — continues iteration
	for ( i = 0; i < N; i++ ) {
		ctx.xv[ i * 2 ] = 1.0;
		ctx.xv[ (i * 2) + 1 ] = 0.0;
	}
	ctx.xv[ 2 ] = 5.0; // distinct max at index 1
	zlacon( N, ctx.V, 1, 0, ctx.X, 1, 0, ctx.EST, ctx.KASE );

	// Case 4 -> KASE=1, back to JUMP=3 if conditions match, OR KASE=1 final stage
	assert.strictEqual( ctx.KASE[ 0 ], 1 );
});

test( 'zlacon: case-3 EST<=estold falls through to final, then case-5 temp>EST', function t() {
	const N = 4;
	const ctx = setJumpZ( N, 3 );
	let i;
	for ( i = 0; i < N; i++ ) {
		ctx.xv[ i * 2 ] = 0.0001;
		ctx.xv[ (i * 2) + 1 ] = 0.0;
	}
	ctx.EST[ 0 ] = 1e6;
	zlacon( N, ctx.V, 1, 0, ctx.X, 1, 0, ctx.EST, ctx.KASE );

	// Should be JUMP=5, KASE=1
	assert.strictEqual( ctx.KASE[ 0 ], 1 );

	// Drive case-5 with large X to exercise temp > EST
	for ( i = 0; i < N; i++ ) {
		ctx.xv[ i * 2 ] = 1e9;
		ctx.xv[ (i * 2) + 1 ] = 0.0;
	}
	zlacon( N, ctx.V, 1, 0, ctx.X, 1, 0, ctx.EST, ctx.KASE );
	assert.strictEqual( ctx.KASE[ 0 ], 0 );
	assert.ok( ctx.EST[ 0 ] > 1e6 );
});

test( 'zlacon: stops at ITMAX = 5 iterations, then takes the alternating-sign vector', function t() {
	// An operator that never lets the estimate converge: each product with a unit vector grows, and each `A**H * sign(x)` puts its largest entry at a new index. The reference iterates while ITER < ITMAX (ITER starts at 2), so after three more unit vectors it falls through to the alternating-sign test vector X(i) = (-1)**(i+1) * (1 + (i-1)/(N-1)).
	const N = 4;
	const V = new Complex128Array( N );
	const X = new Complex128Array( N );
	const xv = reinterpret( X );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	let units = 0;
	let calls = 0;
	let last = null;
	let r = 0;
	let i;
	while ( true ) {
		zlacon( N, V, 1, 0, X, 1, 0, EST, KASE );
		calls += 1;
		if ( KASE[ 0 ] === 0 ) {
			break;
		}
		if ( KASE[ 0 ] === 1 ) {
			last = Array.from( xv );
			if ( last.filter( function nz( v ) { return v !== 0.0; } ).length === 1 ) {
				units += 1;
			}
			r += 1;
			for ( i = 0; i < N; i++ ) {
				xv[ 2 * i ] = Math.pow( 10.0, r );
				xv[ ( 2 * i ) + 1 ] = 0.0;
			}
		} else {
			for ( i = 0; i < N; i++ ) {
				xv[ 2 * i ] = 1.0;
				xv[ ( 2 * i ) + 1 ] = 0.0;
			}
			xv[ 2 * ( r % N ) ] = 2.0;
		}
		assert.ok( calls < 40, 'estimator terminates' );
	}
	assert.strictEqual( units, 4, 'unit vectors (first, then three iterations)' );
	assert.strictEqual( calls, 12, 'reverse-communication calls' );
	assert.deepStrictEqual( last, [ 1.0, 0.0, -( 1.0 + ( 1.0 / 3.0 ) ), 0.0, 1.0 + ( 2.0 / 3.0 ), 0.0, -2.0, 0.0 ] );
});

test( 'zlacon: with non-unit strides', function t() {
	const N = 3;
	const A = new Float64Array( 2 * N * N );
	A[ 0 ] = 2.0;
	A[ ((1 * N) + 1) * 2 ] = 3.0;
	A[ ((2 * N) + 2) * 2 ] = 1.0;

	const sV = 2;
	const sX = 2;
	const V = makeComplex128Array( N * sV );
	const X = makeComplex128Array( N * sX );
	const xv = reinterpret( X );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );

	const tmp = new Float64Array( N * 2 );
	let iters = 0;
	let i;
	while ( true ) {
		zlacon( N, V, sV, 0, X, sX, 0, EST, KASE );
		if ( KASE[ 0 ] === 0 ) {
			break;
		}
		iters += 1;

		// Pack X strided -> dense
		const xx = new Float64Array( N * 2 );
		for ( i = 0; i < N; i++ ) {
			xx[ i * 2 ] = xv[ (i * sX) * 2 ];
			xx[ (i * 2) + 1 ] = xv[ ((i * sX) * 2) + 1 ];
		}
		if ( KASE[ 0 ] === 1 ) {
			applyA( A, xx, tmp, N );
		} else {
			applyAH( A, xx, tmp, N );
		}
		for ( i = 0; i < N; i++ ) {
			xv[ (i * sX) * 2 ] = tmp[ i * 2 ];
			xv[ ((i * sX) * 2) + 1 ] = tmp[ (i * 2) + 1 ];
		}
		if ( iters > 100 ) {
			throw new Error( 'iter cap' );
		}
	}
	assert.ok( EST[ 0 ] > 0.0 && EST[ 0 ] <= 3.0 + 1e-9 );
});

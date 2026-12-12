/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlacn2 from './../lib/strided.js';
import identity3x3 from './fixtures/identity_3x3.json' with { type: 'json' };
import upperTri4x4 from './fixtures/upper_tri_4x4.json' with { type: 'json' };
import oneByOne from './fixtures/1x1.json' with { type: 'json' };
import diag5x5 from './fixtures/diag_5x5.json' with { type: 'json' };
import dense3x3 from './fixtures/dense_3x3.json' with { type: 'json' };


// HELPERS //

function applyA( A, x, y, N ) {
	let i, j, s;
	for ( i = 0; i < N; i++ ) {
		s = 0.0;
		for ( j = 0; j < N; j++ ) {
			s += A[ ( i * N ) + j ] * x[ j ];
		}
		y[ i ] = s;
	}
}

function applyAT( A, x, y, N ) {
	let i, j, s;
	for ( i = 0; i < N; i++ ) {
		s = 0.0;
		for ( j = 0; j < N; j++ ) {
			s += A[ ( j * N ) + i ] * x[ j ];
		}
		y[ i ] = s;
	}
}

function drive( N, A, V, X, ISGN, EST, KASE, ISAVE ) {
	let iters, i;

	iters = 0;
	const tmp = new Float64Array( N );
	while ( true ) {
		dlacn2( N, V, 1, 0, X, 1, 0, ISGN, 1, 0, EST, KASE, ISAVE, 1, 0 );
		if ( KASE[ 0 ] === 0 ) {
			break;
		}
		iters += 1;
		if ( KASE[ 0 ] === 1 ) {
			applyA( A, X, tmp, N );
		} else {
			applyAT( A, X, tmp, N );
		}
		for ( i = 0; i < N; i++ ) {
			X[ i ] = tmp[ i ];
		}
		if ( iters > 100 ) {
			throw new Error( 'iter cap' );
		}
	}
	return iters;
}

function close( got, expected, tol ) {
	return Math.abs( got - expected ) <= tol * ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
}


// FIXTURES //

// Matrices from test/fortran/test_dlacn2.f90, stored row-major (applyA/applyAT):
var FIXTURE_CASES = [
	{
		'tc': identity3x3,
		'N': 3,
		'A': [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ]
	},
	{
		'tc': upperTri4x4,
		'N': 4,
		'A': [
			1.0, 2.0, 3.0, 4.0,
			0.0, 1.0, 0.0, 0.0,
			0.0, 0.0, 1.0, 0.0,
			0.0, 0.0, 0.0, 1.0
		]
	},
	{
		'tc': oneByOne,
		'N': 1,
		'A': [ 7.0 ]
	},
	{
		'tc': diag5x5,
		'N': 5,
		'A': [
			2.0, 0.0, 0.0, 0.0, 0.0,
			0.0, -5.0, 0.0, 0.0, 0.0,
			0.0, 0.0, 3.0, 0.0, 0.0,
			0.0, 0.0, 0.0, 1.0, 0.0,
			0.0, 0.0, 0.0, 0.0, 4.0
		]
	},
	{
		'tc': dense3x3,
		'N': 3,
		'A': [
			1.0, -2.0, 3.0,
			4.0, 5.0, -6.0,
			-7.0, 8.0, 9.0
		]
	}
];


// TESTS //

FIXTURE_CASES.forEach( function each( c ) {
	test( 'dlacn2: reference fixture ' + c.tc.name, function t() {
		const N = c.N;
		const V = new Float64Array( N );
		const X = new Float64Array( N );
		const ISGN = new Int32Array( N );
		const EST = new Float64Array( 1 );
		const KASE = new Int32Array( 1 );
		const ISAVE = new Int32Array( 3 );
		const iters = drive( N, c.A, V, X, ISGN, EST, KASE, ISAVE );
		assert.ok( close( EST[ 0 ], c.tc.est, 1e-14 ), 'est: expected ' + c.tc.est + ', got ' + EST[ 0 ] );
		assert.strictEqual( iters, c.tc.iterations, 'iterations' );
		assert.strictEqual( KASE[ 0 ], 0, 'KASE' );
	});
});

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dlacn2, 'function', 'main export is a function' );
});

test( 'dlacn2: N=0 has no quick return (reference DLACN2: KASE=0 on entry sets ISAVE(1)=1, KASE=1)', function t() {
	const ISAVE = new Int32Array( 3 );
	const ISGN = new Int32Array( 1 );
	const KASE = new Int32Array( 1 );
	const EST = new Float64Array( 1 );
	const V = new Float64Array( 1 );
	const X = new Float64Array( [ 42.0 ] );
	dlacn2( 0, V, 1, 0, X, 1, 0, ISGN, 1, 0, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( KASE[ 0 ], 1, 'KASE' );
	assert.strictEqual( ISAVE[ 0 ], 1, 'ISAVE(1)' );
	assert.strictEqual( X[ 0 ], 42.0, 'X untouched' );

	// Second call (ISAVE(1)=1, N /= 1): EST = DASUM(0, X) = 0, KASE = 2, ISAVE(1) = 2.
	dlacn2( 0, V, 1, 0, X, 1, 0, ISGN, 1, 0, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( KASE[ 0 ], 2, 'KASE' );
	assert.strictEqual( ISAVE[ 0 ], 2, 'ISAVE(1)' );
	assert.strictEqual( EST[ 0 ], 0.0, 'EST' );
});

test( 'dlacn2: throws RangeError for negative N', function t() {
	const ISAVE = new Int32Array( 3 );
	const ISGN = new Int32Array( 1 );
	const KASE = new Int32Array( 1 );
	const EST = new Float64Array( 1 );
	const V = new Float64Array( 1 );
	const X = new Float64Array( 1 );
	assert.throws( function throws() {
		dlacn2( -1, V, 1, 0, X, 1, 0, ISGN, 1, 0, EST, KASE, ISAVE, 1, 0 );
	}, RangeError );
});

test( 'dlacn2: N=1 quick return inside main loop', function t() {
	const N = 1;
	const A = [ 7.0 ];
	const V = new Float64Array( N );
	const X = new Float64Array( N );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	drive( N, A, V, X, ISGN, EST, KASE, ISAVE );
	assert.ok( close( EST[ 0 ], 7.0, 1e-12 ), 'est = ||A||_1 for 1x1' );
	assert.strictEqual( KASE[ 0 ], 0 );
});

test( 'dlacn2: identity 3x3', function t() {
	const N = 3;
	const A = [
		1.0, 0.0, 0.0,
		0.0, 1.0, 0.0,
		0.0, 0.0, 1.0
	];
	const V = new Float64Array( N );
	const X = new Float64Array( N );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	drive( N, A, V, X, ISGN, EST, KASE, ISAVE );
	assert.ok( close( EST[ 0 ], 1.0, 1e-9 ), 'est ~ 1' );
});

test( 'dlacn2: diag(1,2,3,4) 4x4', function t() {
	const N = 4;
	const A = [
		1.0, 0.0, 0.0, 0.0,
		0.0, 2.0, 0.0, 0.0,
		0.0, 0.0, 3.0, 0.0,
		0.0, 0.0, 0.0, 4.0
	];
	const V = new Float64Array( N );
	const X = new Float64Array( N );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	drive( N, A, V, X, ISGN, EST, KASE, ISAVE );
	assert.ok( EST[ 0 ] >= 1.0 && EST[ 0 ] <= 4.0 + 1e-9 );
});

test( 'dlacn2: diag(1..5) 5x5', function t() {
	const N = 5;
	const A = new Array( N * N );
	const V = new Float64Array( N );
	const X = new Float64Array( N );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	let i;
	for ( i = 0; i < N * N; i++ ) {
		A[ i ] = 0.0;
	}
	for ( i = 0; i < N; i++ ) {
		A[ ( i * N ) + i ] = i + 1;
	}
	drive( N, A, V, X, ISGN, EST, KASE, ISAVE );
	assert.ok( EST[ 0 ] >= 1.0 && EST[ 0 ] <= 5.0 + 1e-9 );
});

test( 'dlacn2: dense 3x3', function t() {
	const N = 3;
	const A = [
		1.0, 2.0, 3.0,
		4.0, 5.0, 6.0,
		7.0, 8.0, 9.0
	];
	const V = new Float64Array( N );
	const X = new Float64Array( N );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	drive( N, A, V, X, ISGN, EST, KASE, ISAVE );
	assert.ok( EST[ 0 ] > 0.0 && EST[ 0 ] <= 18.0 + 1e-9 );
});

test( 'dlacn2: upper triangular 4x4', function t() {
	const N = 4;
	const A = [
		1.0, 1.0, 1.0, 1.0,
		0.0, 1.0, 1.0, 1.0,
		0.0, 0.0, 1.0, 1.0,
		0.0, 0.0, 0.0, 1.0
	];
	const V = new Float64Array( N );
	const X = new Float64Array( N );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	drive( N, A, V, X, ISGN, EST, KASE, ISAVE );
	assert.ok( EST[ 0 ] > 0.0 && EST[ 0 ] <= 4.0 + 1e-9 );
});

test( 'dlacn2: sign-cycling path', function t() {
	const N = 4;
	const A = [
		1.0, -1.0, 1.0, -1.0,
		1.0, 1.0, -1.0, -1.0,
		1.0, -1.0, -1.0, 1.0,
		1.0, 1.0, 1.0, 1.0
	];
	const V = new Float64Array( N );
	const X = new Float64Array( N );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	drive( N, A, V, X, ISGN, EST, KASE, ISAVE );
	assert.ok( EST[ 0 ] > 0.0 );
	assert.strictEqual( KASE[ 0 ], 0 );
});

test( 'dlacn2: large 8x8 to exercise iteration cap', function t() {
	const N = 8;
	const A = new Array( N * N );
	const V = new Float64Array( N );
	const X = new Float64Array( N );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	let i, j;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			A[ ( i * N ) + j ] = 1.0 + ( ( ( i * 7 ) + ( j * 3 ) ) % 5 );
		}
	}
	drive( N, A, V, X, ISGN, EST, KASE, ISAVE );
	assert.ok( EST[ 0 ] > 0.0 );
});

test( 'dlacn2: zero matrix', function t() {
	const N = 3;
	const A = [
		0.0, 0.0, 0.0,
		0.0, 0.0, 0.0,
		0.0, 0.0, 0.0
	];
	const V = new Float64Array( N );
	const X = new Float64Array( N );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	drive( N, A, V, X, ISGN, EST, KASE, ISAVE );
	assert.ok( close( EST[ 0 ], 0.0, 1e-12 ) );
});

test( 'dlacn2: matrix with negative entries', function t() {
	const N = 4;
	const A = [
		-2.0, -1.0, -1.0, -1.0,
		-1.0, -2.0, -1.0, -1.0,
		-1.0, -1.0, -2.0, -1.0,
		-1.0, -1.0, -1.0, -2.0
	];
	const V = new Float64Array( N );
	const X = new Float64Array( N );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	drive( N, A, V, X, ISGN, EST, KASE, ISAVE );
	assert.ok( EST[ 0 ] > 0.0 );
});

test( 'dlacn2: tridiagonal 5x5', function t() {
	const N = 5;
	const A = [
		2.0, 1.0, 0.0, 0.0, 0.0,
		1.0, 2.0, 1.0, 0.0, 0.0,
		0.0, 1.0, 2.0, 1.0, 0.0,
		0.0, 0.0, 1.0, 2.0, 1.0,
		0.0, 0.0, 0.0, 1.0, 2.0
	];
	const V = new Float64Array( N );
	const X = new Float64Array( N );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	drive( N, A, V, X, ISGN, EST, KASE, ISAVE );
	assert.ok( EST[ 0 ] > 0.0 && EST[ 0 ] <= 4.0 + 1e-9 );
});

test( 'dlacn2: constant matrix all-ones (sign cycling)', function t() {
	const N = 4;
	const A = [
		1.0, 1.0, 1.0, 1.0,
		1.0, 1.0, 1.0, 1.0,
		1.0, 1.0, 1.0, 1.0,
		1.0, 1.0, 1.0, 1.0
	];
	const V = new Float64Array( N );
	const X = new Float64Array( N );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	drive( N, A, V, X, ISGN, EST, KASE, ISAVE );
	assert.ok( EST[ 0 ] > 0.0 );
});

test( 'dlacn2: hilbert-like 6x6', function t() {
	const N = 6;
	const A = new Array( N * N );
	const V = new Float64Array( N );
	const X = new Float64Array( N );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	let i, j;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			A[ ( i * N ) + j ] = 1.0 / ( i + j + 1 );
		}
	}
	drive( N, A, V, X, ISGN, EST, KASE, ISAVE );
	assert.ok( EST[ 0 ] > 0.0 );
});

test( 'dlacn2: diag with one large entry', function t() {
	const N = 5;
	const A = [
		1.0, 0.0, 0.0, 0.0, 0.0,
		0.0, 1.0, 0.0, 0.0, 0.0,
		0.0, 0.0, 9.0, 0.0, 0.0,
		0.0, 0.0, 0.0, 1.0, 0.0,
		0.0, 0.0, 0.0, 0.0, 1.0
	];
	const V = new Float64Array( N );
	const X = new Float64Array( N );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	drive( N, A, V, X, ISGN, EST, KASE, ISAVE );
	assert.ok( EST[ 0 ] > 0.0 && EST[ 0 ] <= 9.0 + 1e-9 );
});

test( 'dlacn2: enter with KASE=1, ISAVE[0]=1 (continuation)', function t() {
	const N = 3;
	const V = new Float64Array( N );
	const X = new Float64Array( [ 0.5, -0.5, 1.0 ] );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( [ 1 ] );
	const ISAVE = new Int32Array( [ 1, 0, 0 ] );
	dlacn2( N, V, 1, 0, X, 1, 0, ISGN, 1, 0, EST, KASE, ISAVE, 1, 0 );
	assert.ok( EST[ 0 ] > 0.0 );
	assert.strictEqual( KASE[ 0 ], 2 );
	assert.strictEqual( ISGN[ 0 ], 1 );
	assert.strictEqual( ISGN[ 1 ], -1 );
	assert.strictEqual( ISGN[ 2 ], 1 );
});

test( 'dlacn2: enter with KASE=2, ISAVE[0]=2 (continuation)', function t() {
	const N = 3;
	const V = new Float64Array( N );
	const X = new Float64Array( [ 0.1, 1.5, 0.3 ] );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( [ 2 ] );
	const ISAVE = new Int32Array( [ 2, 0, 0 ] );
	dlacn2( N, V, 1, 0, X, 1, 0, ISGN, 1, 0, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( KASE[ 0 ], 1 );
	assert.strictEqual( X[ 0 ], 0.0 );
	assert.strictEqual( X[ 1 ], 1.0 );
	assert.strictEqual( X[ 2 ], 0.0 );
});

test( 'dlacn2: case-3 cycling path (signs match)', function t() {
	const N = 3;
	const V = new Float64Array( N );
	const X = new Float64Array( [ 0.5, 0.5, 0.5 ] );
	const ISGN = new Int32Array( [ 1, 1, 1 ] );
	const EST = new Float64Array( [ 1.0 ] );
	const KASE = new Int32Array( [ 1 ] );
	const ISAVE = new Int32Array( [ 3, 0, 2 ] );
	dlacn2( N, V, 1, 0, X, 1, 0, ISGN, 1, 0, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( ISAVE[ 0 ], 5 );
	assert.strictEqual( KASE[ 0 ], 1 );
});

test( 'dlacn2: case-3 EST<=estold falls through to final', function t() {
	const N = 4;
	const V = new Float64Array( N );
	const X = new Float64Array( [ 0.01, -0.01, 0.01, -0.01 ] );
	const ISGN = new Int32Array( [ 1, 1, 1, 1 ] );
	const EST = new Float64Array( [ 1000.0 ] );
	const KASE = new Int32Array( [ 1 ] );
	const ISAVE = new Int32Array( [ 3, 0, 2 ] );
	dlacn2( N, V, 1, 0, X, 1, 0, ISGN, 1, 0, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( ISAVE[ 0 ], 5 );
	assert.strictEqual( KASE[ 0 ], 1 );
});

test( 'dlacn2: case-3 sign-update branch (to case 4)', function t() {
	const N = 4;
	const V = new Float64Array( N );
	const X = new Float64Array( [ 1.0, -2.0, 3.0, 4.0 ] );
	const ISGN = new Int32Array( [ 1, 1, 1, 1 ] );
	const EST = new Float64Array( [ 0.5 ] );
	const KASE = new Int32Array( [ 1 ] );
	const ISAVE = new Int32Array( [ 3, 0, 2 ] );
	dlacn2( N, V, 1, 0, X, 1, 0, ISGN, 1, 0, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( ISAVE[ 0 ], 4 );
	assert.strictEqual( KASE[ 0 ], 2 );
});

test( 'dlacn2: case-4 continue branch', function t() {
	const N = 4;
	const V = new Float64Array( N );
	const X = new Float64Array( [ 1.0, 5.0, 2.0, 3.0 ] );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( [ 1.0 ] );
	const KASE = new Int32Array( [ 2 ] );
	const ISAVE = new Int32Array( [ 4, 0, 2 ] );
	dlacn2( N, V, 1, 0, X, 1, 0, ISGN, 1, 0, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( ISAVE[ 0 ], 3 );
	assert.strictEqual( ISAVE[ 2 ], 3 );
	assert.strictEqual( KASE[ 0 ], 1 );
});

test( 'dlacn2: case-4 fall-through to final after iter==ITMAX', function t() {
	const N = 4;
	const V = new Float64Array( N );
	const X = new Float64Array( [ 1.0, 5.0, 2.0, 3.0 ] );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( [ 1.0 ] );
	const KASE = new Int32Array( [ 2 ] );
	const ISAVE = new Int32Array( [ 4, 0, 5 ] );
	dlacn2( N, V, 1, 0, X, 1, 0, ISGN, 1, 0, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( ISAVE[ 0 ], 5 );
	assert.strictEqual( KASE[ 0 ], 1 );
});

test( 'dlacn2: case-5 temp>EST update', function t() {
	const N = 3;
	const V = new Float64Array( N );
	const X = new Float64Array( [ 100.0, 100.0, 100.0 ] );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( [ 1.0 ] );
	const KASE = new Int32Array( [ 1 ] );
	const ISAVE = new Int32Array( [ 5, 0, 0 ] );
	dlacn2( N, V, 1, 0, X, 1, 0, ISGN, 1, 0, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( KASE[ 0 ], 0 );
	assert.ok( EST[ 0 ] > 60.0 );
	assert.strictEqual( V[ 0 ], 100.0 );
});

test( 'dlacn2: case-5 temp<=EST (no update)', function t() {
	const N = 3;
	const V = new Float64Array( N );
	const X = new Float64Array( [ 0.1, 0.1, 0.1 ] );
	const ISGN = new Int32Array( N );
	const EST = new Float64Array( [ 1000.0 ] );
	const KASE = new Int32Array( [ 1 ] );
	const ISAVE = new Int32Array( [ 5, 0, 0 ] );
	dlacn2( N, V, 1, 0, X, 1, 0, ISGN, 1, 0, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( KASE[ 0 ], 0 );
	assert.strictEqual( EST[ 0 ], 1000.0 );
});

test( 'dlacn2: with non-unit strides', function t() {
	const N = 3;
	const A = [
		2.0, 0.0, 0.0,
		0.0, 3.0, 0.0,
		0.0, 0.0, 1.0
	];
	const sV = 2;
	const sX = 2;
	const sI = 2;
	const sS = 2;
	const V = new Float64Array( N * sV );
	const X = new Float64Array( N * sX );
	const ISGN = new Int32Array( N * sI );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 * sS );
	const tmp = new Float64Array( N );
	let iters = 0;
	let i, xx;
	while ( true ) {
		dlacn2( N, V, sV, 0, X, sX, 0, ISGN, sI, 0, EST, KASE, ISAVE, sS, 0 );
		if ( KASE[ 0 ] === 0 ) {
			break;
		}
		iters += 1;
		xx = new Float64Array( N );
		for ( i = 0; i < N; i++ ) {
			xx[ i ] = X[ i * sX ];
		}
		if ( KASE[ 0 ] === 1 ) {
			applyA( A, xx, tmp, N );
		} else {
			applyAT( A, xx, tmp, N );
		}
		for ( i = 0; i < N; i++ ) {
			X[ i * sX ] = tmp[ i ];
		}
		if ( iters > 100 ) {
			throw new Error( 'iter cap' );
		}
	}
	assert.ok( EST[ 0 ] > 0.0 && EST[ 0 ] <= 3.0 + 1e-9 );
});

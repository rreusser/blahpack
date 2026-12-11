/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, readdirSync } from 'node:fs';
import { resolve } from 'node:path';
import dgeev from './../lib/strided.js';
import dgehrd from './../../dgehrd/lib/base.js';
import { importWithDependencies } from './../../../../test/harness/constants.js';


// FUNCTIONS //

/**
* Constructs a column-major matrix from a row-major 2D array.
*/
function colMajor( rows ) {
	const n = rows.length;
	const m = rows[ 0 ].length;
	const out = new Float64Array( n * m );
	let i, j;
	for ( j = 0; j < m; j++ ) {
		for ( i = 0; i < n; i++ ) {
			out[ i + j * n ] = rows[ i ][ j ];
		}
	}
	return out;
}

/**
* Computes the 2-norm of a vector.
*/
function norm2( v, n ) {
	let s = 0.0;
	let i;
	for ( i = 0; i < n; i++ ) {
		s += v[ i ] * v[ i ];
	}
	return Math.sqrt( s );
}

/**
* Verifies A_v = lambda_v for real eigenvalue.
* Returns the max relative residual |A_v - lambda_v| / (|lambda| * |v| + eps).
*/
function checkRealEigenvector( A, n, lambda, v, offsetV, strideV ) {
	let maxErr, err, i, j;

	const Av = new Float64Array( n );
	for ( i = 0; i < n; i++ ) {
		Av[ i ] = 0.0;
		for ( j = 0; j < n; j++ ) {
			Av[ i ] += A[ i + j * n ] * v[ offsetV + j * strideV ];
		}
	}
	maxErr = 0.0;
	for ( i = 0; i < n; i++ ) {
		err = Math.abs( Av[ i ] - lambda * v[ offsetV + i * strideV ] );
		maxErr = Math.max( maxErr, err );
	}
	return maxErr;
}

/**
* Verifies A_(vr + i_vi) = (wr + i_wi)_(vr + i*vi) for complex eigenvalue pair.
* Returns the max absolute residual.
*/
function checkComplexEigenvector( A, n, wr, wi, vr, vi, strideV ) {
	let maxErr, i, j;

	const Avr = new Float64Array( n );
	const Avi = new Float64Array( n );
	for ( i = 0; i < n; i++ ) {
		Avr[ i ] = 0.0;
		Avi[ i ] = 0.0;
		for ( j = 0; j < n; j++ ) {
			Avr[ i ] += A[ i + j * n ] * vr[ j * strideV ];
			Avi[ i ] += A[ i + j * n ] * vi[ j * strideV ];
		}
	}
	maxErr = 0.0;
	for ( i = 0; i < n; i++ ) {
		maxErr = Math.max( maxErr,
			Math.abs( Avr[ i ] - ( wr * vr[ i * strideV ] - wi * vi[ i * strideV ] ) ),
			Math.abs( Avi[ i ] - ( wr * vi[ i * strideV ] + wi * vr[ i * strideV ] ) )
		);
	}
	return maxErr;
}

/**
* Sorts eigenvalues by real part then imaginary part for comparison.
*/
function sortedEigenvalues( wr, wi, n ) {
	const pairs = [];
	let i;
	for ( i = 0; i < n; i++ ) {
		pairs.push( [ wr[ i ], wi[ i ] ] );
	}
	pairs.sort( function cmp( a, b ) {
		if ( a[ 0 ] !== b[ 0 ] ) { return a[ 0 ] - b[ 0 ]; }
		return a[ 1 ] - b[ 1 ];
	});
	return pairs;
}


// TESTS //

test( 'dgeev: N=0 returns immediately', function t() {
	const A = new Float64Array( 1 );
	const WR = new Float64Array( 1 );
	const WI = new Float64Array( 1 );
	const VL = new Float64Array( 1 );
	const VR = new Float64Array( 1 );
	const work = new Float64Array( 1 ); // N=0: minWork = max(1,4*0) = 1

	const info = dgeev( 'compute-vectors', 'compute-vectors', 0, A, 1, 0, 0, WR, 1, 0, WI, 1, 0, VL, 1, 1, 0, VR, 1, 1, 0, work, 1, 0 );
	assert.equal( info, 0 );
});

test( 'dgeev: N=1 scalar eigenvalue', function t() {
	const A = new Float64Array( [ 7.5 ] );
	const WR = new Float64Array( 1 );
	const WI = new Float64Array( 1 );
	const VL = new Float64Array( 1 );
	const VR = new Float64Array( 1 );
	const work = new Float64Array( 4 ); // N=1: minWork = max(1,4*1) = 4

	const info = dgeev( 'compute-vectors', 'compute-vectors', 1, A, 1, 1, 0, WR, 1, 0, WI, 1, 0, VL, 1, 1, 0, VR, 1, 1, 0, work, 1, 0 );
	assert.equal( info, 0 );
	assert.equal( WR[ 0 ], 7.5 );
	assert.equal( WI[ 0 ], 0.0 );
	assert.equal( VL[ 0 ], 1.0 );
	assert.equal( VR[ 0 ], 1.0 );
});

test( 'dgeev: 4x4 diagonal matrix (all real eigenvalues)', function t() {
	const A = colMajor([
		[ 1, 0, 0, 0 ],
		[ 0, 2, 0, 0 ],
		[ 0, 0, 3, 0 ],
		[ 0, 0, 0, 4 ]
	]);
	const Acopy = new Float64Array( A );
	const n = 4;
	const WR = new Float64Array( n );
	const WI = new Float64Array( n );
	const VL = new Float64Array( n * n );
	const VR = new Float64Array( n * n );
	const work = new Float64Array( Math.max( 1, 4 * n ) );
	let i, resid;

	const info = dgeev( 'compute-vectors', 'compute-vectors', n, A, 1, n, 0, WR, 1, 0, WI, 1, 0, VL, 1, n, 0, VR, 1, n, 0, work, 1, 0 );
	assert.equal( info, 0, 'info should be 0' );

	// All imaginary parts should be zero
	for ( i = 0; i < n; i++ ) {
		assert.equal( WI[ i ], 0.0, 'WI[' + i + '] should be 0' );
	}

	// Eigenvalues should be 1, 2, 3, 4 (in some order)
	const expected = sortedEigenvalues( [ 1, 2, 3, 4 ], [ 0, 0, 0, 0 ], n );
	const actual = sortedEigenvalues( WR, WI, n );
	for ( i = 0; i < n; i++ ) {
		assert.ok( Math.abs( actual[ i ][ 0 ] - expected[ i ][ 0 ] ) < 1e-12,
			'eigenvalue ' + i + ' real part' );
	}

	// Verify A*v = lambda*v for each right eigenvector
	for ( i = 0; i < n; i++ ) {
		resid = checkRealEigenvector( Acopy, n, WR[ i ], VR, i * n, 1 );
		assert.ok( resid < 1e-12, 'right eigenvector ' + i + ' residual: ' + resid );
	}
});

test( 'dgeev: 4x4 with complex conjugate eigenvalue pairs', function t() {
	const A = colMajor([
		[ 0, 1, 0, 0 ],
		[-1, 0, 0, 0 ],
		[ 0, 0, 0, 2 ],
		[ 0, 0, -2, 0 ]
	]);
	const Acopy = new Float64Array( A );
	const n = 4;
	const WR = new Float64Array( n );
	const WI = new Float64Array( n );
	const VR = new Float64Array( n * n );
	const VL = new Float64Array( n * n );
	const work = new Float64Array( Math.max( 1, 4 * n ) );
	let i, resid;

	const info = dgeev( 'compute-vectors', 'compute-vectors', n, A, 1, n, 0, WR, 1, 0, WI, 1, 0, VL, 1, n, 0, VR, 1, n, 0, work, 1, 0 );
	assert.equal( info, 0, 'info should be 0' );

	const expected = sortedEigenvalues( [ 0, 0, 0, 0 ], [ -2, -1, 1, 2 ], n );
	const actual = sortedEigenvalues( WR, WI, n );
	for ( i = 0; i < n; i++ ) {
		assert.ok( Math.abs( actual[ i ][ 0 ] - expected[ i ][ 0 ] ) < 1e-12,
			'eigenvalue ' + i + ' real part' );
		assert.ok( Math.abs( actual[ i ][ 1 ] - expected[ i ][ 1 ] ) < 1e-12,
			'eigenvalue ' + i + ' imag part' );
	}

	for ( i = 0; i < n; i++ ) {
		if ( WI[ i ] === 0.0 ) {
			resid = checkRealEigenvector( Acopy, n, WR[ i ], VR, i * n, 1 );
			assert.ok( resid < 1e-12, 'right eigenvector ' + i + ' residual: ' + resid );
		} else if ( WI[ i ] > 0.0 ) {
			resid = checkComplexEigenvector( Acopy, n, WR[ i ], WI[ i ],
				VR.subarray( i * n ), VR.subarray( ( i + 1 ) * n ), 1 );
			assert.ok( resid < 1e-12, 'complex right eigenvector ' + i + ' residual: ' + resid );
		}
	}
});

test( 'dgeev: eigenvalues only (JOBVL=N, JOBVR=N)', function t() {
	const A = colMajor([
		[ 4, -5, 0, 0 ],
		[ 2, -3, 0, 0 ],
		[ 0, 0, 1, 1 ],
		[ 0, 0, -1, 1 ]
	]);
	const n = 4;
	const WR = new Float64Array( n );
	const WI = new Float64Array( n );
	const VL = new Float64Array( 1 );
	const VR = new Float64Array( 1 );
	const work = new Float64Array( Math.max( 1, 3 * n ) ); // eigenvalues only: minWork = 3*N
	let i;

	const info = dgeev( 'no-vectors', 'no-vectors', n, A, 1, n, 0, WR, 1, 0, WI, 1, 0, VL, 1, 1, 0, VR, 1, 1, 0, work, 1, 0 );
	assert.equal( info, 0, 'info should be 0' );

	const expected = sortedEigenvalues( [ -1, 1, 1, 2 ], [ 0, -1, 1, 0 ], n );
	const actual = sortedEigenvalues( WR, WI, n );
	for ( i = 0; i < n; i++ ) {
		assert.ok( Math.abs( actual[ i ][ 0 ] - expected[ i ][ 0 ] ) < 1e-12,
			'eigenvalue ' + i + ' real part' );
		assert.ok( Math.abs( actual[ i ][ 1 ] - expected[ i ][ 1 ] ) < 1e-12,
			'eigenvalue ' + i + ' imag part' );
	}
});

test( 'dgeev: right eigenvectors only (JOBVR=V)', function t() {
	const A = colMajor([
		[ 1, 2, 3 ],
		[ 0, 4, 5 ],
		[ 0, 0, 6 ]
	]);
	const Acopy = new Float64Array( A );
	const n = 3;
	const WR = new Float64Array( n );
	const WI = new Float64Array( n );
	const VL = new Float64Array( 1 );
	const VR = new Float64Array( n * n );
	const work = new Float64Array( Math.max( 1, 4 * n ) );
	let i, resid;

	const info = dgeev( 'no-vectors', 'compute-vectors', n, A, 1, n, 0, WR, 1, 0, WI, 1, 0, VL, 1, 1, 0, VR, 1, n, 0, work, 1, 0 );
	assert.equal( info, 0, 'info should be 0' );

	const expected = sortedEigenvalues( [ 1, 4, 6 ], [ 0, 0, 0 ], n );
	const actual = sortedEigenvalues( WR, WI, n );
	for ( i = 0; i < n; i++ ) {
		assert.ok( Math.abs( actual[ i ][ 0 ] - expected[ i ][ 0 ] ) < 1e-12 );
	}

	for ( i = 0; i < n; i++ ) {
		resid = checkRealEigenvector( Acopy, n, WR[ i ], VR, i * n, 1 );
		assert.ok( resid < 1e-12, 'right eigenvector ' + i + ' residual: ' + resid );
	}
});

test( 'dgeev: left eigenvectors only (JOBVL=V)', function t() {
	const A = colMajor([
		[ 1, 2, 3 ],
		[ 0, 4, 5 ],
		[ 0, 0, 6 ]
	]);
	const n = 3;
	const WR = new Float64Array( n );
	const WI = new Float64Array( n );
	const VL = new Float64Array( n * n );
	const VR = new Float64Array( 1 );
	const work = new Float64Array( Math.max( 1, 4 * n ) );
	let i, nrm;

	const info = dgeev( 'compute-vectors', 'no-vectors', n, A, 1, n, 0, WR, 1, 0, WI, 1, 0, VL, 1, n, 0, VR, 1, 1, 0, work, 1, 0 );
	assert.equal( info, 0, 'info should be 0' );

	const expected = sortedEigenvalues( [ 1, 4, 6 ], [ 0, 0, 0 ], n );
	const actual = sortedEigenvalues( WR, WI, n );
	for ( i = 0; i < n; i++ ) {
		assert.ok( Math.abs( actual[ i ][ 0 ] - expected[ i ][ 0 ] ) < 1e-12 );
	}

	for ( i = 0; i < n; i++ ) {
		nrm = norm2( VL.subarray( i * n, ( i + 1 ) * n ), n );
		assert.ok( nrm > 0.5, 'left eigenvector ' + i + ' should be normalized, norm=' + nrm );
	}
});

test( 'dgeev: mixed real and complex eigenvalues', function t() {
	const A = colMajor([
		[ 1, 0, 0, 0 ],
		[ 0, 2, 0, 0 ],
		[ 0, 0, 0, -1 ],
		[ 0, 0, 1, 0 ]
	]);
	const Acopy = new Float64Array( A );
	const n = 4;
	const WR = new Float64Array( n );
	const WI = new Float64Array( n );
	const VL = new Float64Array( n * n );
	const VR = new Float64Array( n * n );
	const work = new Float64Array( Math.max( 1, 4 * n ) );
	let i, resid;

	const info = dgeev( 'compute-vectors', 'compute-vectors', n, A, 1, n, 0, WR, 1, 0, WI, 1, 0, VL, 1, n, 0, VR, 1, n, 0, work, 1, 0 );
	assert.equal( info, 0 );

	const expected = sortedEigenvalues( [ 0, 0, 1, 2 ], [ -1, 1, 0, 0 ], n );
	const actual = sortedEigenvalues( WR, WI, n );
	for ( i = 0; i < n; i++ ) {
		assert.ok( Math.abs( actual[ i ][ 0 ] - expected[ i ][ 0 ] ) < 1e-12,
			'eigenvalue ' + i + ' real part' );
		assert.ok( Math.abs( actual[ i ][ 1 ] - expected[ i ][ 1 ] ) < 1e-12,
			'eigenvalue ' + i + ' imag part' );
	}

	for ( i = 0; i < n; i++ ) {
		if ( WI[ i ] === 0.0 ) {
			resid = checkRealEigenvector( Acopy, n, WR[ i ], VR, i * n, 1 );
			assert.ok( resid < 1e-12, 'right eigenvector ' + i + ' residual: ' + resid );
		} else if ( WI[ i ] > 0.0 ) {
			resid = checkComplexEigenvector( Acopy, n, WR[ i ], WI[ i ],
				VR.subarray( i * n ), VR.subarray( ( i + 1 ) * n ), 1 );
			assert.ok( resid < 1e-12, 'complex right eigenvector ' + i + ' residual: ' + resid );
		}
	}
});

test( 'dgeev: general non-symmetric 3x3', function t() {
	const A = colMajor([
		[ 2, 1, 0 ],
		[ 0, 3, 1 ],
		[ 0, 0, 1 ]
	]);
	const Acopy = new Float64Array( A );
	const n = 3;
	const WR = new Float64Array( n );
	const WI = new Float64Array( n );
	const VL = new Float64Array( n * n );
	const VR = new Float64Array( n * n );
	const work = new Float64Array( Math.max( 1, 4 * n ) );
	let i, resid;

	const info = dgeev( 'compute-vectors', 'compute-vectors', n, A, 1, n, 0, WR, 1, 0, WI, 1, 0, VL, 1, n, 0, VR, 1, n, 0, work, 1, 0 );
	assert.equal( info, 0 );

	const expected = sortedEigenvalues( [ 1, 2, 3 ], [ 0, 0, 0 ], n );
	const actual = sortedEigenvalues( WR, WI, n );
	for ( i = 0; i < n; i++ ) {
		assert.ok( Math.abs( actual[ i ][ 0 ] - expected[ i ][ 0 ] ) < 1e-12 );
	}

	for ( i = 0; i < n; i++ ) {
		resid = checkRealEigenvector( Acopy, n, WR[ i ], VR, i * n, 1 );
		assert.ok( resid < 1e-12, 'right eigenvector ' + i + ' residual: ' + resid );
	}
});

test( 'dgeev: 2x2 with complex eigenvalues', function t() {
	// A = [[1, -1], [1, 1]] has eigenvalues 1 +/- i
	const A = colMajor([
		[ 1, -1 ],
		[ 1, 1 ]
	]);
	const Acopy = new Float64Array( A );
	const n = 2;
	const WR = new Float64Array( n );
	const WI = new Float64Array( n );
	const VL = new Float64Array( n * n );
	const VR = new Float64Array( n * n );
	const work = new Float64Array( Math.max( 1, 4 * n ) );
	let resid;

	const info = dgeev( 'compute-vectors', 'compute-vectors', n, A, 1, n, 0, WR, 1, 0, WI, 1, 0, VL, 1, n, 0, VR, 1, n, 0, work, 1, 0 );
	assert.equal( info, 0 );

	assert.ok( Math.abs( WR[ 0 ] - 1.0 ) < 1e-12, 'WR[0] = 1' );
	assert.ok( Math.abs( Math.abs( WI[ 0 ] ) - 1.0 ) < 1e-12, 'WI[0] = +/- 1' );
	assert.ok( Math.abs( WR[ 1 ] - 1.0 ) < 1e-12, 'WR[1] = 1' );
	assert.equal( WI[ 0 ] + WI[ 1 ], 0.0, 'WI conjugate pair' );

	if ( WI[ 0 ] > 0 ) {
		resid = checkComplexEigenvector( Acopy, n, WR[ 0 ], WI[ 0 ],
			VR.subarray( 0 ), VR.subarray( n ), 1 );
		assert.ok( resid < 1e-12, 'complex right eigenvector residual: ' + resid );
	}
});

test( 'dgeev: the reference minimum WORK (4*N, 3*N) suffices past the blocking threshold (ticket 0100)', function t() {
	let seed = 7;
	let opt, lo, i, r;
	function rnd() {
		seed = ( seed * 16807 ) % 2147483647;
		return ( seed / 2147483647 ) - 0.5;
	}
	function run( jobv, N, A0, lwork ) {
		const A = new Float64Array( A0 );
		const WR = new Float64Array( N );
		const WI = new Float64Array( N );
		const VL = new Float64Array( N * N );
		const VR = new Float64Array( N * N );
		const info = dgeev( jobv, jobv, N, A, 1, N, 0, WR, 1, 0, WI, 1, 0, VL, 1, N, 0, VR, 1, N, 0, new Float64Array( lwork ), 1, 0 );
		return [ info, Array.from( WR ), Array.from( WI ), VR ];
	}
	function residual( N, A0, r ) {
		// max_j || A*v_j - lambda_j*v_j || for the right eigenvectors (complex pairs as v = x +- i*y)
		let worst = 0.0;
		let re, im, xr, xi, k, j, l;
		for ( j = 0; j < N; j++ ) {
			const wr = r[ 1 ][ j ];
			const wi = r[ 2 ][ j ];
			const jr = ( wi > 0.0 ) ? j : ( ( wi < 0.0 ) ? j - 1 : j );
			const sgn = ( wi < 0.0 ) ? -1.0 : 1.0;
			for ( k = 0; k < N; k++ ) {
				re = 0.0;
				im = 0.0;
				for ( l = 0; l < N; l++ ) {
					xr = r[ 3 ][ l + ( jr * N ) ];
					xi = ( wi === 0.0 ) ? 0.0 : sgn * r[ 3 ][ l + ( ( jr + 1 ) * N ) ];
					re += A0[ k + ( l * N ) ] * xr;
					im += A0[ k + ( l * N ) ] * xi;
				}
				xr = r[ 3 ][ k + ( jr * N ) ];
				xi = ( wi === 0.0 ) ? 0.0 : sgn * r[ 3 ][ k + ( ( jr + 1 ) * N ) ];
				re -= ( wr * xr ) - ( wi * xi );
				im -= ( wr * xi ) + ( wi * xr );
				worst = Math.max( worst, Math.abs( re ), Math.abs( im ) );
			}
		}
		return worst;
	}
	const N = 40; // > NB+1 so the optimum blocks dgehrd; <= NMIN so dhseqr does not adapt to the length
	const A0 = new Float64Array( N * N );
	for ( i = 0; i < A0.length; i++ ) {
		A0[ i ] = rnd();
	}
	opt = run( 'compute-vectors', N, A0, 200 * N );
	r = run( 'compute-vectors', N, A0, 4 * N );
	assert.equal( r[ 0 ], 0, 'info' );
	for ( i = 0; i < N; i++ ) {
		assert.ok( Math.abs( r[ 1 ][ i ] - opt[ 1 ][ i ] ) < 1e-12, 'WR[' + i + ']' );
		assert.ok( Math.abs( r[ 2 ][ i ] - opt[ 2 ][ i ] ) < 1e-12, 'WI[' + i + ']' );
	}
	assert.ok( residual( N, A0, r ) < 1e-12, 'A*v = lambda*v' );
	lo = run( 'no-vectors', N, A0, 3 * N );
	assert.equal( lo[ 0 ], 0, 'info' );
	for ( i = 0; i < N; i++ ) {
		assert.ok( Math.abs( lo[ 1 ][ i ] - opt[ 1 ][ i ] ) < 1e-12, 'WR[' + i + ']' );
		assert.ok( Math.abs( lo[ 2 ][ i ] - opt[ 2 ][ i ] ) < 1e-12, 'WI[' + i + ']' );
	}

	// One below the reference minimums throws:
	assert.throws( function throws() {
		run( 'compute-vectors', N, A0, ( 4 * N ) - 1 );
	}, /WORK array must have at least 160 elements/ );
	assert.throws( function throws() {
		run( 'no-vectors', N, A0, ( 3 * N ) - 1 );
	}, /WORK array must have at least 120 elements/ );
});

test( 'dgeev: the reference cases match every output the Fortran program prints, bit for bit (ticket 0119)', function t() {
	// Each fixture holds A as its N x N block (a_input) and VL/VR only when the case computes them.
	const dir = resolve( import.meta.dirname, 'fixtures' );
	const files = readdirSync( dir ).filter( ( f ) => f.endsWith( '.json' ) );
	let checked = 0;
	let tc;
	let n;
	let k;
	let f;
	let i;
	for ( k = 0; k < files.length; k++ ) {
		tc = JSON.parse( readFileSync( resolve( dir, files[ k ] ), 'utf8' ) );
		if ( tc.a_input === void 0 ) {
			continue;
		}
		n = tc.n;
		const out = {
			'wr': new Float64Array( n ),
			'wi': new Float64Array( n ),
			'vl': new Float64Array( n * n ),
			'vr': new Float64Array( n * n )
		};
		const info = dgeev( ( tc.vl === void 0 ) ? 'no-vectors' : 'compute-vectors', ( tc.vr === void 0 ) ? 'no-vectors' : 'compute-vectors', n, new Float64Array( tc.a_input ), 1, n, 0, out.wr, 1, 0, out.wi, 1, 0, out.vl, 1, n, 0, out.vr, 1, n, 0, new Float64Array( 64 ), 1, 0 ); // 64: the Fortran program's LWORK (with more, dtrevc3 back-transforms blocked)
		assert.equal( info, tc.info, tc.name + ': info' );
		for ( f of [ 'wr', 'wi', 'vl', 'vr' ] ) {
			if ( tc[ f ] === void 0 ) {
				continue;
			}
			for ( i = 0; i < tc[ f ].length; i++ ) {
				assert.ok( Object.is( out[ f ][ i ], tc[ f ][ i ] ), tc.name + ': ' + f + '[' + i + '] expected ' + tc[ f ][ i ] + ', got ' + out[ f ][ i ] );
			}
		}
		checked += 1;
	}
	assert.equal( checked, 7, 'cases with an input' );
});

test( 'dgeev: after a QR failure on a scaled matrix, eigenvalues isolated by balancing (below ilo) are unscaled', async function t() {
	const mod = await importWithDependencies( new URL( './../lib/base.js', import.meta.url ), {
		'../../dgehrd/lib/base.js': function nanDgehrd( n, ilo, ihi, H, sh1, sh2, oH ) {
			const out = dgehrd.apply( null, arguments ); // eslint-disable-line prefer-rest-params
			// A NaN in the active block of H (rows ilo..ihi) keeps dhseqr from converging there:
			H[ oH + ( ilo * sh1 ) + ( ilo * sh2 ) ] = NaN;
			return out;
		}
	});
	const N = 4;
	const scales = [ 1e-300, 1e300 ];
	const jobs = [ 'no-vectors', 'compute-vectors' ];
	let info;
	let i;
	let WR;
	let WI;
	let A;
	let s;
	let k;
	for ( k = 0; k < scales.length; k++ ) {
		for ( s = 0; s < jobs.length; s++ ) {
			// Column 0 is zero below the diagonal, so dgebal isolates the eigenvalue 3*scale (reference ILO = 2):
			A = colMajor( [
				[ 3.0, 1.0, 2.0, -1.0 ],
				[ 0.0, 1.0, 2.0, 0.5 ],
				[ 0.0, 4.0, -1.0, 1.0 ],
				[ 0.0, 1.0, 3.0, 2.0 ]
			]);
			for ( i = 0; i < A.length; i++ ) {
				A[ i ] *= scales[ k ];
			}
			WR = new Float64Array( N );
			WI = new Float64Array( N );
			info = mod.default( jobs[ s ], jobs[ s ], N, A, 1, N, 0, WR, 1, 0, WI, 1, 0, new Float64Array( N * N ), 1, N, 0, new Float64Array( N * N ), 1, N, 0, new Float64Array( 200 ), 1, 0 ); // eslint-disable-line max-len
			assert.ok( info > 0, jobs[ s ] + ', scale ' + scales[ k ] + ': info > 0 (got ' + info + ')' );
			assert.ok( Math.abs( WR[ 0 ] - ( 3.0 * scales[ k ] ) ) <= 1e-14 * 3.0 * scales[ k ], jobs[ s ] + ', scale ' + scales[ k ] + ': WR[0] unscaled (got ' + WR[ 0 ] + ')' ); // eslint-disable-line max-len
			assert.equal( WI[ 0 ], 0.0, jobs[ s ] + ', scale ' + scales[ k ] + ': WI[0]' );
		}
	}
});

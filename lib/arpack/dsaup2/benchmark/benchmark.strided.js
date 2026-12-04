/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from ARPACK (arpack-ng 3.9.1), Copyright (c) 1996-2008 Rice
* University. Developed by D.C. Sorensen, R.B. Lehoucq, C. Yang, and
* K. Maschhoff, under the BSD-3-Clause license. See LICENSE.txt in the
* repository root for the full license text and upstream attribution.
*/

'use strict';

// MODULES //

import bench from '@stdlib/bench/lib/index.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import pkg from './../package.json' with { type: 'json' };
import dsaup2 from './../lib/index.js';


// FUNCTIONS //

/**
* Creates a benchmark function.
*
* @private
* @param {PositiveInteger} N - order of the problem
* @returns {Function} benchmark function
*/
function createBenchmark( N ) {
	const nev0 = 2;
	const np0 = 3;
	const ncv = nev0 + np0;
	const A = new Float64Array( N * N );
	const resid0 = new Float64Array( N );
	let i;
	for ( i = 0; i < N; i++ ) {
		A[ i + ( i * N ) ] = 2.0;
		if ( i < N - 1 ) {
			A[ i + ( ( i + 1 ) * N ) ] = -1.0;
			A[ ( i + 1 ) + ( i * N ) ] = -1.0;
		}
		resid0[ i ] = 1.0 + ( 0.1 * ( i + 1 ) );
	}
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let bounds, resid, mxiter, state, workl, workd, ipntr, info, ritz, ido;
		let nev, np, acc, V, H, Q, p, q, r, c, j;

		b.tic();
		for ( j = 0; j < b.iterations; j++ ) {
			resid = new Float64Array( resid0 );
			V = new Float64Array( N * ncv );
			H = new Float64Array( ncv * 2 );
			Q = new Float64Array( ncv * ncv );
			ritz = new Float64Array( ncv );
			bounds = new Float64Array( ncv );
			workl = new Float64Array( 3 * ncv );
			workd = new Float64Array( 3 * N );
			ipntr = new Int32Array( 3 );
			ido = new Int32Array( 1 );
			nev = new Int32Array( [ nev0 ] );
			np = new Int32Array( [ np0 ] );
			mxiter = new Int32Array( [ 100 ] );
			state = {};
			info = 1;
			do {
				info = dsaup2.strided( state, ido, 'standard', N, 'LM', nev, np, 0.0, resid, 1, 0, 1, 1, 1, mxiter, V, 1, N, 0, H, 1, ncv, 0, ritz, 1, 0, bounds, 1, 0, Q, 1, ncv, 0, workl, 1, 0, ipntr, 1, 0, workd, 1, 0, info );
				if ( ido[ 0 ] === -1 || ido[ 0 ] === 1 ) {
					p = ipntr[ 0 ];
					q = ipntr[ 1 ];
					for ( r = 0; r < N; r++ ) {
						acc = 0.0;
						for ( c = 0; c < N; c++ ) {
							acc += A[ r + ( c * N ) ] * workd[ p + c ];
						}
						workd[ q + r ] = acc;
					}
				}
			} while ( ido[ 0 ] !== 99 );
			if ( Number.isNaN( ritz[ 0 ] ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( Number.isNaN( ritz[ 0 ] ) ) {
			b.fail( 'should not return NaN' );
		}
		b.pass( 'benchmark finished' );
		b.end();
	}
}


// MAIN //

/**
* Main execution sequence.
*
* @private
*/
function main() {
	let i, N;
	for ( i = 3; i <= 7; i++ ) {
		N = pow( 2, i );
		bench( pkg.name + ':size=' + N, createBenchmark( N ) );
	}
}

main();

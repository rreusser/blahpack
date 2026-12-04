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
import dsaitr from './../lib/strided.js';


// FUNCTIONS //

/**
* Creates a benchmark function.
*
* @private
* @param {PositiveInteger} N - order of the problem
* @returns {Function} benchmark function
*/
function createBenchmark( N ) {
	const np = 3;
	const resid0 = new Float64Array( N );
	let i;
	for ( i = 0; i < N; i++ ) {
		resid0[ i ] = 1.0 + ( 0.1 * i );
	}
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let resid, rnorm, state, workd, ipntr, ido, V, H, s, r, j;

		b.tic();
		for ( j = 0; j < b.iterations; j++ ) {
			resid = new Float64Array( resid0 );
			s = 0.0;
			for ( r = 0; r < N; r++ ) {
				s += resid[ r ] * resid[ r ];
			}
			rnorm = new Float64Array( [ Math.sqrt( s ) ] );
			V = new Float64Array( N * np );
			H = new Float64Array( np * 2 );
			workd = new Float64Array( 3 * N );
			ipntr = new Int32Array( 3 );
			ido = new Int32Array( 1 );
			state = {};
			for ( r = 0; r < N; r++ ) {
				workd[ r ] = resid[ r ];
			}
			do {
				dsaitr( state, ido, 'standard', N, 0, np, 1, resid, 1, 0, rnorm, V, 1, N, 0, H, 1, np, 0, ipntr, 1, 0, workd, 1, 0 );
				if ( ido[ 0 ] === -1 || ido[ 0 ] === 1 || ido[ 0 ] === 2 ) {
					for ( r = 0; r < N; r++ ) {
						workd[ ipntr[ 1 ] + r ] = 2.0 * workd[ ipntr[ 0 ] + r ];
					}
				}
			} while ( ido[ 0 ] !== 99 );
			if ( Number.isNaN( rnorm[ 0 ] ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( Number.isNaN( rnorm[ 0 ] ) ) {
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
	for ( i = 2; i <= 6; i++ ) {
		N = pow( 2, i );
		bench( pkg.name + ':size=' + N, createBenchmark( N ) );
	}
}

main();

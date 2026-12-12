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
import dgetv0 from './../lib/strided.js';


// FUNCTIONS //

/**
* Creates a benchmark function.
*
* @private
* @param {PositiveInteger} N - order of the problem
* @returns {Function} benchmark function
*/
function createBenchmark( N ) {
	const V = new Float64Array( N );
	const resid = new Float64Array( N );
	const workd = new Float64Array( 2*N );
	const rnorm = new Float64Array( 1 );
	const ipntr = new Int32Array( 3 );
	const ido = new Int32Array( 1 );
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		const ierr = new Int32Array( 1 );
		let state, guard, i, r, p, q;

		b.tic();
		for ( i = 0; i < b.iterations; i++ ) {
			state = {};
			ido[ 0 ] = 0;
			guard = 0;
			while ( guard++ < 100 ) {
				dgetv0( state, ido, 'standard', 1, false, N, 0, V, 1, N, 0, resid, 1, 0, rnorm, ipntr, 1, 0, workd, 1, 0, ierr );
				if ( ido[ 0 ] === 99 ) {
					break;
				}
				p = ipntr[ 0 ];
				q = ipntr[ 1 ];
				for ( r = 0; r < N; r++ ) {
					// OP = 2*I (a trivial operator, sufficient for timing):
					workd[ q + r ] = 2.0 * workd[ p + r ];
				}
			}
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
	const min = 1;
	const max = 6;
	let N, i;
	for ( i = min; i <= max; i++ ) {
		N = pow( 2, i );
		bench( pkg.name + ':size=' + N, createBenchmark( N ) );
	}
}

main();

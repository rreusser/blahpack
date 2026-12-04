/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import bench from '@stdlib/bench/lib/index.js';
import uniform from '@stdlib/random/array/uniform/lib/index.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import dgetsqrhrt from './../lib/dgetsqrhrt.js';


// VARIABLES //

const pkg = pkgJson.name;
/** @type {{ dtype: 'float64' }} */
const options = {
	'dtype': 'float64'
};


// FUNCTIONS //

/**
* Creates a benchmark function.
*
* @private
* @param {PositiveInteger} N - column count (matrix is `(2N)`-by-`N`)
* @returns {Function} benchmark function
*/
function createBenchmark( N ) {
	const M = 2 * N;
	const mb1 = N + 4;
	const nb1 = ( N >= 8 ) ? 8 : N;
	const nb2 = ( N >= 4 ) ? 4 : N;
	const nb1local = ( nb1 < N ) ? nb1 : N;
	const nb2local = ( nb2 < N ) ? nb2 : N;
	const numAllRowBlocks = Math.max( 1, Math.ceil( ( M - N ) / ( mb1 - N ) ) );
	const lwt = numAllRowBlocks * N * nb1local;
	const lw2 = nb1local * Math.max( nb1local, N - nb1local );
	const lwork = lwt + ( N * N ) + Math.max( lw2, N );
	const A = uniform( M * N, -1.0, 1.0, options );
	const T = new Float64Array( nb2local * N );
	const WORK = new Float64Array( lwork );
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let y, i;

		b.tic();
		for ( i = 0; i < b.iterations; i++ ) {
			A[ 0 ] += 1.0;
			y = dgetsqrhrt( 'column-major', M, N, mb1, nb1, nb2, A, M, T, ( ( nb2 < N ) ? nb2 : N ), WORK );
			if ( Number.isNaN( y ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( Number.isNaN( y ) ) {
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
	let N, f, i;

	const min = 1; // 2^min
	const max = 6; // 2^max

	for ( i = min; i <= max; i++ ) {
		N = pow( 2, i );
		f = createBenchmark( N );
		bench( format( '%s:N=%d', pkg, N ), f );
	}
}

main();

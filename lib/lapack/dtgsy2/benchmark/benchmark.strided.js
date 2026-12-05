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

import bench from '@stdlib/bench/lib/index.js';
import uniform from '@stdlib/random/array/uniform/lib/index.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import dtgsy2 from './../lib/strided.js';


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
* @param {PositiveInteger} N - problem size
* @returns {Function} benchmark function
*/
function createBenchmark( N ) {
	const A = uniform( N * N, -10.0, 10.0, options );
	const B = uniform( N * N, -10.0, 10.0, options );
	const C = uniform( N * N, -10.0, 10.0, options );
	const D = uniform( N * N, -10.0, 10.0, options );
	const E = uniform( N * N, -10.0, 10.0, options );
	const F = uniform( N * N, -10.0, 10.0, options );
	const scale = uniform( N * N, -10.0, 10.0, options );
	const rdsum = uniform( N * N, -10.0, 10.0, options );
	const rdscal = uniform( N * N, -10.0, 10.0, options );
	const IWORK = new Int32Array( (4 * N * N) + (64 * N) );
	const pq = new Int32Array( N * N );
	let j, k;

	// Structured inputs: Upper triangular (Schur form with 1-by-1 blocks).
	for ( j = 0; j < N; j++ ) {
		for ( k = j + 1; k < N; k++ ) {
			A[ k + ( j * N ) ] = 0.0;
		}
	}
	for ( j = 0; j < N; j++ ) {
		for ( k = j + 1; k < N; k++ ) {
			B[ k + ( j * N ) ] = 0.0;
		}
	}
	for ( j = 0; j < N; j++ ) {
		for ( k = j + 1; k < N; k++ ) {
			D[ k + ( j * N ) ] = 0.0;
		}
	}
	for ( j = 0; j < N; j++ ) {
		for ( k = j + 1; k < N; k++ ) {
			E[ k + ( j * N ) ] = 0.0;
		}
	}
	const CInit = C.slice();
	const FInit = F.slice();
	const rdsumInit = rdsum.slice();
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let out, i;

		b.tic();
		for ( i = 0; i < b.iterations; i++ ) {
			// Restore the structured inputs the routine overwrites:
			C.set( CInit );
			F.set( FInit );
			rdsum.set( rdsumInit );
			out = dtgsy2( 'no-transpose', 1, N, N, A, 1, N, 0, B, 1, N, 0, C, 1, N, 0, D, 1, N, 0, E, 1, N, 0, F, 1, N, 0, scale, rdsum, rdscal, IWORK, 1, 0, pq );
			if ( Number.isNaN( out ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( Number.isNaN( out ) ) {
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

	const min = 1; // 10^min
	const max = 2; // 10^max

	for ( i = min; i <= max; i++ ) {
		N = pow( 10, i );
		f = createBenchmark( N );
		bench( format( '%s:strided:N=%d', pkg, N ), f );
	}
}

main();

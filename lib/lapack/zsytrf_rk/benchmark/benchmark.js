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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { reinterpret, format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import zsytrfrk from './../lib/zsytrf_rk.js';


// VARIABLES //

const pkg = pkgJson.name;



// FUNCTIONS //

/**
* Creates a benchmark function.
*
* @private
* @param {PositiveInteger} N - matrix order
* @returns {Function} benchmark function
*/
function createBenchmark( N ) {
	let i;

	// Build a deterministic complex symmetric matrix with diagonally dominant diagonal for numerical stability.
	const Aref = new Complex128Array( N * N );
	const v = reinterpret( Aref, 0 );
	for ( i = 0; i < N * N; i += 1 ) {
		v[ 2 * i ] = Math.sin( i * 0.13 );
		v[ ( 2 * i ) + 1 ] = 0.1 * Math.cos( i * 0.07 );
	}
	for ( i = 0; i < N; i += 1 ) {
		v[ 2 * ( ( i * N ) + i ) ] = N + 1.0;
		v[ ( 2 * ( ( i * N ) + i ) ) + 1 ] = 0.0;
	}
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let IPIV, A, e, y, k;

		b.tic();
		for ( k = 0; k < b.iterations; k += 1 ) {
			A = new Complex128Array( Aref.buffer.slice( 0 ) );
			e = new Complex128Array( N );
			IPIV = new Int32Array( N );
			y = zsytrfrk( 'column-major', 'lower', N, A, N, e, 1, IPIV, 1, null );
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

	const min = 1; // 10^min
	const max = 2; // 10^max — N=100 is enough to exercise the blocked path; N=1000 is too slow for routine benchmarking

	for ( i = min; i <= max; i += 1 ) {
		N = pow( 10, i );
		f = createBenchmark( N );
		bench( format( '%s:N=%d', pkg, N ), f );
	}
}

main();

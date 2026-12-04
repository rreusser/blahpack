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
import zhetrfRook from './../lib/zhetrf_rook.js';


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
	let idx, i, j;

	// Build a Hermitian matrix (lower triangle stored), diagonally dominant for stability.
	const Aref = new Complex128Array( N * N );
	const Av = reinterpret( Aref, 0 );
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i < N; i++ ) {
			idx = ( ( j * N ) + i ) * 2;
			Av[ idx ] = Math.sin( ( i + 1 ) * 0.7 ) * Math.cos( ( j + 1 ) * 0.3 ); // eslint-disable-line max-len
			Av[ idx + 1 ] = ( i === j ) ? 0.0 : 0.2 * Math.sin( ( i - j ) * 0.21 ); // eslint-disable-line max-len
		}
		idx = ( ( j * N ) + j ) * 2;
		Av[ idx ] = N + 1.0;
		Av[ idx + 1 ] = 0.0;
	}
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let IPIV, A, y, k;

		b.tic();
		for ( k = 0; k < b.iterations; k++ ) {
			A = new Complex128Array( Aref );
			IPIV = new Int32Array( N );
			y = zhetrfRook( 'column-major', 'lower', N, A, N, IPIV, 1, null );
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

	for ( i = min; i <= max; i++ ) {
		N = pow( 10, i );
		f = createBenchmark( N );
		bench( format( '%s:N=%d', pkg, N ), f );
	}
}

main();

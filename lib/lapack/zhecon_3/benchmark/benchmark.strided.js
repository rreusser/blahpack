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
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import zhecon3 from './../lib/strided.js';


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

	const A = new Complex128Array( N * N );
	const Av = new Float64Array( A.buffer );
	for ( i = 0; i < N; i += 1 ) {
		Av[ ( ( ( i * N ) + i ) * 2 ) ] = ( N * 2 ) + 1;
	}
	const e = new Complex128Array( N );
	const ipiv = new Int32Array( N );
	for ( i = 0; i < N; i += 1 ) {
		ipiv[ i ] = i;
	}
	const work = new Complex128Array( 2 * N );
	const rcond = new Float64Array( 1 );
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let info, k;

		b.tic();
		for ( k = 0; k < b.iterations; k += 1 ) {
			info = zhecon3( 'upper', N, A, 1, N, 0, e, 1, 0, ipiv, 1, 0, 1.0, rcond, work, 1, 0 );
			if ( Number.isNaN( rcond[ 0 ] ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( info !== 0 ) {
			b.fail( 'unexpected info' );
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
	let len, f, i;

	const min = 1; // 10^min
	const max = 2; // 10^max

	for ( i = min; i <= max; i += 1 ) {
		len = pow( 10, i );
		f = createBenchmark( len );
		bench( format( '%s:strided:N=%d', pkg, len ), f );
	}
}

main();

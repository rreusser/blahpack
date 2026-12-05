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
import { format, reinterpret } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import strided from './../lib/strided.js';


// VARIABLES //

const pkg = pkgJson.name;



// FUNCTIONS //

/**
* Creates a benchmark function.
*
* @private
* @param {PositiveInteger} M - number of rows of A
* @returns {Function} benchmark function
*/
function createBenchmark( M ) {
	let i;

	// Use M-by-(2*M) (l = M):
	const N = 2 * M;
	const l = M;
	const Complex128Array2 = Complex128Array;

	const Atpl = new Complex128Array2( M * N );
	const v = reinterpret( Atpl, 0 );
	for ( i = 0; i < 2 * M * N; i++ ) {
		v[ i ] = ( ( i % 7 ) - 3 ) * 0.25;
	}
	const TAUtpl = new Complex128Array2( M );
	const workTpl = new Complex128Array2( M );

	const A = new Complex128Array2( M * N );
	const TAU = new Complex128Array2( M );
	const work = new Complex128Array2( M );

	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let out, k;

		b.tic();
		for ( k = 0; k < b.iterations; k++ ) {
			A.set( Atpl );
			TAU.set( TAUtpl );
			work.set( workTpl );
			out = strided( M, N, l, A, 1, M, 0, TAU, 1, 0, work, 1, 0 );
			if ( Number.isNaN( reinterpret( out, 0 )[ 0 ] ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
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
	let M, f, i;

	const min = 1; // 10^min
	const max = 2; // 10^max

	for ( i = min; i <= max; i++ ) {
		M = pow( 10, i );
		f = createBenchmark( M );
		bench( format( '%s:strided:M=%d', pkg, M ), f );
	}
}

main();

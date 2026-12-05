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
import Complex64Array from '@stdlib/array/complex64/lib/index.js';
import uniform from '@stdlib/random/array/uniform/lib/index.js';
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import zlag2c from './../lib/strided.js';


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
* @param {PositiveInteger} N - matrix dimension
* @returns {Function} benchmark function
*/
function createBenchmark( N ) {
	const Arr = uniform( 2 * N * N, -10.0, 10.0, options );
	const A = new Complex128Array( Arr );
	const SA = new Complex64Array( N * N );
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let info, i;
		b.tic();
		for ( i = 0; i < b.iterations; i++ ) {
			info = zlag2c( N, N, A, 1, N, 0, SA, 1, N, 0 );
			if ( info !== 0 ) {
				b.fail( 'unexpected info' );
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
	let i;

	const sizes = [ 4, 16, 64, 256 ];
	for ( i = 0; i < sizes.length; i++ ) {
		bench( format( '%s:strided:N=%d', pkg, sizes[ i ] ), createBenchmark( sizes[ i ] ) );
	}
}

main();

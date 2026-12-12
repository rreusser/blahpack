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
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import dlarrf from './../lib/strided.js';


// VARIABLES //

const pkg = pkgJson.name;
const PIVMIN = 2.2250738585072014e-308;


// FUNCTIONS //

/**
* Builds a benchmark-ready tridiagonal cluster of order `len`.
*
* @private
* @param {PositiveInteger} len - matrix order
* @returns {Function} benchmark function
*/
function createBenchmark( len ) {
	let i;

	const d = new Float64Array( len );
	const l = new Float64Array( len );
	const ld = new Float64Array( len );
	const w = new Float64Array( len );
	const wgap = new Float64Array( len );
	const werr = new Float64Array( len );
	const sigma = new Float64Array( 1 );
	const dplus = new Float64Array( len );
	const lplus = new Float64Array( len );
	const work = new Float64Array( 2 * len );
	for ( i = 0; i < len; i++ ) {
		d[ i ] = ( len - i ) + 0.5;
		l[ i ] = 0.1;
		ld[ i ] = d[ i ] * l[ i ];
		w[ i ] = ( i + 1 ) + 0.01;
		wgap[ i ] = 0.9;
		werr[ i ] = 1e-4;
	}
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
		for ( k = 0; k < b.iterations; k++ ) {
			// eslint-disable-next-line max-len
			info = dlarrf( len, d, 1, 0, l, 1, 0, ld, 1, 0, 0, len - 1, w, 1, 0, wgap, 1, 0, werr, 1, 0, len + 1, 1.0, 1.0, PIVMIN, sigma, dplus, 1, 0, lplus, 1, 0, work, 1, 0 );
			if ( Number.isNaN( info ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( Number.isNaN( info ) ) {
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
	let len, f, i;

	const min = 1; // 10^min
	const max = 3; // 10^max

	for ( i = min; i <= max; i++ ) {
		len = pow( 10, i );
		f = createBenchmark( len );
		bench( format( '%s:strided:len=%d', pkg, len ), f );
	}
}

main();

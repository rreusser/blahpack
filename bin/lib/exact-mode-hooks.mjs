/**
* Module resolve hooks for bin/exact-mode.mjs.
*
* 1. lib/mixed.js resolves to lib/mixed-exact.js (ticket 0152, CONVENTIONS C6).
* 2. Each kernel that keeps a considered divergence from the reference's operation order (CONVENTIONS X8, ticket 0133)
*    resolves, for its callers, to its reference translation bench/<k>-opt/variants/v0-reference.js, which matches
*    gfortran bit for bit (bench/audit-0133/<k>.md, "Oracle"). A caller's tests can then compare with the Fortran
*    fixtures exactly. The kernel's own files and tests, and the bench folders, keep the shipped kernel, so it stays
*    the code under test there.
*/

import { fileURLToPath, pathToFileURL } from 'node:url';
import path from 'node:path';

const ROOT = path.resolve( path.dirname( fileURLToPath( import.meta.url ) ), '..', '..' );
const DEFAULT = pathToFileURL( path.join( ROOT, 'lib', 'mixed.js' ) ).href;
const EXACT = pathToFileURL( path.join( ROOT, 'lib', 'mixed-exact.js' ) ).href;
const BENCH = pathToFileURL( path.join( ROOT, 'bench' ) ).href + '/';

// Kernels that stay divergent, with the branches that diverge (keep in sync with each module's DIFFERENCES.md):
const DIVERGENT = [
	'dnrm2', // in-range inputs: four partial sums instead of one left-to-right sum (2.2x faster)
	'dznrm2', // as dnrm2 (1.6x faster)
	'dsyr2k', // trans = 'no-transpose': two dot-form passes (a fused reference-order tile is 8-19% slower from order 256)
	'dtrsm', // (left, lower, transpose) and (right, lower, no-transpose), the outward branches
	'ztrsm' // (left, lower, transpose or conjugate-transpose) and (right, lower, no-transpose)
];
const KERNELS = new Map();
for ( const k of DIVERGENT ) {
	KERNELS.set( pathToFileURL( path.join( ROOT, 'lib', 'blas', k, 'lib', 'base.js' ) ).href, {
		'own': pathToFileURL( path.join( ROOT, 'lib', 'blas', k ) ).href + '/',
		'ref': pathToFileURL( path.join( ROOT, 'bench', k + '-opt', 'variants', 'v0-reference.js' ) ).href
	});
}

/**
* Resolve hook.
*
* @param {string} specifier - import specifier
* @param {Object} context - resolve context
* @param {Function} next - next resolve hook
* @returns {Promise<Object>} resolution
*/
export async function resolve( specifier, context, next ) {
	const out = await next( specifier, context );
	if ( out.url === DEFAULT ) {
		return { ...out, 'url': EXACT };
	}
	const k = KERNELS.get( out.url );
	if ( k ) {
		const parent = context.parentURL || '';
		if ( !parent.startsWith( k.own ) && !parent.startsWith( BENCH ) ) {
			return { ...out, 'url': k.ref };
		}
	}
	return out;
}

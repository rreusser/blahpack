/**
* Module resolve hook for bin/exact-mode.mjs: resolves the repository's lib/mixed.js to lib/mixed-exact.js.
*/

import { fileURLToPath, pathToFileURL } from 'node:url';
import path from 'node:path';

const ROOT = path.resolve( path.dirname( fileURLToPath( import.meta.url ) ), '..', '..' );
const DEFAULT = pathToFileURL( path.join( ROOT, 'lib', 'mixed.js' ) ).href;
const EXACT = pathToFileURL( path.join( ROOT, 'lib', 'mixed-exact.js' ) ).href;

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
	return out;
}

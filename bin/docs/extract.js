/**
* Extracts the documentation model ("IR") for every routine.
*
* Sources, in order of authority:
*
*   1. JSDoc in the module source: `lib/index.js` (module summary, examples,
*      and the layout wrapper it default-exports) and `lib/strided.js`.
*   2. `spec/<routine>.json`: parameter roles, intents, shapes and argument
*      checks, generated from the reference Fortran.
*   3. `lib/base.js` imports: the call graph.
*   4. `data/fortran-routine-docs.json`: the reference's routine-level
*      documentation (bin/fortran-docs.mjs), and `examples/index.js`.
*   5. `docs/worked-example.md`, where present: a hand-written worked example
*      (docs/worked-examples.md) whose code bin/docs/run-examples.js runs and
*      whose claims it checks.
*
* Apart from the worked example, nothing here is hand-written prose about a routine. The site is a pure function
* of the code, so it can be deleted and rebuilt at any time.
*
* @module bin/docs/extract
*/

import { readFileSync, existsSync, readdirSync } from 'node:fs';
import { join, resolve } from 'node:path';
import doctrine from 'doctrine';
import { createRequire } from 'node:module';
import { classify, precision, stem } from './taxonomy.js';
import { referenceNotes } from '../fortran-docs.mjs';

const ROOT = resolve( import.meta.dirname, '..', '..' );
const H = createRequire( import.meta.url )( '../../lint/lib/doc-health.cjs' );
const ROUTINE_DOCS = JSON.parse( readFileSync( join( ROOT, 'data', 'fortran-routine-docs.json' ), 'utf8' ) );
const PACKAGE_JSON = JSON.parse( readFileSync( join( ROOT, 'package.json' ), 'utf8' ) );
const ARRAY_ROLES = new Set([ 'matrix', 'banded', 'packed', 'vector', 'workspace', 'index', 'result' ]);
const DTYPE_ARRAY = {
	'float64': 'Float64Array',
	'complex128': 'Complex128Array',
	'int32': 'Int32Array'
};


// HELPERS //

function read( path ) {
	return existsSync( path ) ? readFileSync( path, 'utf8' ) : null;
}

/**
* Returns the JSDoc block immediately preceding `function <name>(`, and the declared parameter list.
*
* @private
* @param {string} src - source text
* @param {string} name - function name
* @returns {(Object|null)} `{ comment, params }`
*/
function functionDoc( src, name ) {
	const re = new RegExp( '(\\/\\*\\*(?:(?!\\*\\/)[\\s\\S])*\\*\\/)\\s*function\\s+' + name + '\\s*\\(([^)]*)\\)' );
	const m = src.match( re );
	if ( !m ) {
		return null;
	}
	const params = m[ 2 ].split( ',' ).map( ( s ) => s.trim() ).filter( Boolean );
	return { 'comment': m[ 1 ], params };
}

/**
* Returns the first module-level JSDoc block that is not the license header.
*
* @private
* @param {string} src - source text
* @returns {(string|null)} comment
*/
function moduleDoc( src ) {
	const blocks = src.match( /\/\*\*(?:(?!\*\/)[\s\S])*\*\//g ) || [];
	for ( const b of blocks ) {
		// Skip the license, empty blocks, and the inline type cast on the
		// default export (`/** @type {…} */ ( fn )`), which is not module doc.
		if ( !/@license/.test( b ) && !/^\/\*\*\s*\*\s*\/$/.test( b ) && !/^\/\*\*\s*@type\b/.test( b ) ) {
			return b;
		}
	}
	return null;
}

function parseDoc( comment ) {
	if ( !comment ) {
		return { 'description': '', 'tags': [] };
	}
	// doctrine reads neither TypeScript's `import('…').T` nor optional record keys
	// (`{IPIV?: T}`), both of which the generated lib/ndarray.js uses (bin/gen-ndarray.mjs):
	// `import('@stdlib/types/ndarray').float64ndarray` → `float64ndarray`, `IPIV?:` → `IPIV:`.
	const value = comment.replace( /^\/\*/, '' ).replace( /\*\/$/, '' )
		.replace( /import\(\s*['"]@stdlib\/types\/ndarray['"]\s*\)\./g, '' )
		.replace( /([\w$])\?:/g, '$1:' );

	// Same parser as the lint gate (lint/lib/doc-health.cjs); takes the comment value.
	return H.parse( value );
}

function typeString( t ) {
	if ( !t ) {
		return null;
	}
	try {
		const s = doctrine.type.stringify( t, { 'compact': true } );

		// Record types (`{info: integer, IPIV: int32ndarray}`) read better spaced:
		return ( s[ 0 ] === '{' ) ? doctrine.type.stringify( t ) : s;
	} catch ( err ) {
		return null;
	}
}

/**
* Splits `name - description` (as used in `@returns {integer} info - ...`).
*
* @private
* @param {string} s - description
* @returns {Object} `{ name, description }`
*/
function splitNamed( s ) {
	const m = ( s || '' ).match( /^([A-Za-z_$][\w$]*)\s+-\s+([\s\S]*)$/ );
	return m ? { 'name': m[ 1 ], 'description': m[ 2 ] } : { 'name': null, 'description': s || '' };
}

const firstSentence = ( md ) => H.firstSentence( md );

/**
* The identifier the docs import the ndarray-object form as (`zggev` → `zggevNd`).
*
* @private
* @param {string} name - routine name
* @returns {string} identifier
*/
function ndarrayIdent( name ) {
	return name.replace( /_(\w)/g, ( _, c ) => c.toUpperCase() ) + 'Nd';
}

function importedFile( src, ident ) {
	const m = src.match( new RegExp( 'import\\s+' + ident + '\\s+from\\s+\'\\./([\\w-]+)\\.js\'' ) );
	return m ? m[ 1 ] : null;
}

function exportedIdent( src ) {
	// `export default fn;` or the typed `export default /** @type {…} */ ( fn );`
	const m = src.match( /export\s+default\s+(?:\/\*\*(?:(?!\*\/)[\s\S])*\*\/\s*)?\(?\s*([A-Za-z_$][\w$]*)\s*\)?\s*;/ );
	return m ? m[ 1 ] : null;
}

/**
* Maps a stride/offset/leading-dimension parameter name to the array operand it addresses.
*
* @private
* @param {string} name - parameter name
* @param {Map} arrays - lowercase array name → array name
* @returns {(Object|null)} `{ operand, aux }`
*/
function operandOf( name, arrays ) {
	const rules = [
		[ /^stride(.+)()$/i, 'stride' ],
		[ /^stride(.+?)([12])$/i, 'stride' ],
		[ /^offset(.+)$/i, 'offset' ],
		[ /^ld(.+)$/i, 'ld' ],
		[ /^inc(.+)$/i, 'stride' ]
	];
	for ( const [ re, aux ] of rules ) {
		const m = name.match( re );
		if ( m ) {
			const key = m[ 1 ].toLowerCase();
			if ( arrays.has( key ) ) {
				return { 'operand': arrays.get( key ), aux, 'dim': m[ 2 ] ? Number( m[ 2 ] ) : null };
			}
		}
	}
	return null;
}

function expr( e ) {
	if ( !e ) {
		return null;
	}
	return e.js || e.fortran || null;
}

/**
* The README's divergence entry for 0-based indices (CONVENTIONS S12), from the spec's
* `base` and `none` fields: every index the JS counts from 0 where the reference counts
* from 1, and every "none" the JS writes as -1 where the reference writes 0. It goes
* first under `### Known divergence from the reference implementation`, which it adds
* when the module's own notes have none.
*
* @private
* @param {string} notes - the module's `## Notes` (Markdown, may be empty)
* @param {(Object|null)} spec - routine spec
* @returns {string} notes with the entry
*/
function withIndexBaseNote( notes, spec ) {
	const HEAD = '### Known divergence from the reference implementation';
	const ps = spec ? spec.params.filter( ( p ) => p.base === 0 ) : [];
	const ones = spec ? spec.params.filter( ( p ) => p.index && p.base === 1 ) : [];
	const list = ( xs ) => {
		const names = xs.map( ( p ) => '`' + p.name + '`' );
		return ( names.length < 2 ) ? names.join( '' ) : names.slice( 0, -1 ).join( ', ' ) + ' and ' + names[ names.length - 1 ];
	};
	if ( ones.length ) {
		// Not yet converted to S12's 0-based indices (bin/spec-gen/index-base-pending.json).
		notes = '-   **1-based index ' + ( ones.length > 1 ? 'arguments' : 'argument' ) + '.** ' + list( ones ) + ( ones.length > 1 ? ' are' : ' is' ) + ' 1-based, as in the reference, unlike the library\'s other indices (CONVENTIONS S12). A future release will make ' + ( ones.length > 1 ? 'them' : 'it' ) + ' 0-based.' + ( notes ? '\n' + notes : '' );
	}
	if ( ps.length === 0 ) {
		return notes;
	}
	const arrays = ps.filter( ( p ) => p.dims && !p.positions );
	const lasts = ps.filter( ( p ) => p.positions === 'last' );
	const perms = ps.filter( ( p ) => p.positions === 'permutation' );
	const scalars = ps.filter( ( p ) => !p.dims );
	const nones = ps.filter( ( p ) => p.none !== void 0 );
	const said = [];
	if ( arrays.length ) {
		said.push( list( arrays ) + ( arrays.length > 1 ? ' hold' : ' holds' ) + ' 0-based indices where the reference\'s are 1-based (one less than the reference\'s values).' );
	}
	if ( perms.length ) {
		said.push( 'The entries of ' + list( perms ) + ' outside `ilo`..`ihi` are 0-based row or column indices where the reference\'s are 1-based (one less than the reference\'s values); the entries inside are scale factors, as in the reference.' + ( /^[dz]ge(bal|evx)$/.test( spec.routine ) ? ' When permuting isolates every eigenvalue (`ilo` = `ihi` = 0 on return), the first entry is a permutation entry too: 0, where the reference\'s is 1.' : '' ) );
	}
	if ( lasts.length ) {
		said.push( 'The last entry of ' + list( lasts ) + ' is a 0-based index where the reference\'s is 1-based; its other entries are flags, as in the reference.' );
	}
	if ( scalars.length ) {
		said.push( list( scalars ) + ( scalars.length > 1 ? ' are' : ' is' ) + ' 0-based where the reference\'s ' + ( scalars.length > 1 ? 'are' : 'is' ) + ' 1-based.' );
	}
	const blocks = ps.filter( ( p ) => p.blocks );
	if ( blocks.length ) {
		said.push( 'A negative entry of ' + list( blocks ) + ', which marks a 2-by-2 pivot block, is the reference\'s value unchanged: `~p` for the 0-based row `p` equals the reference\'s `-(p+1)`; only nonnegative entries are shifted.' );
	}
	if ( nones.length ) {
		said.push( 'Where the reference stores 0 in ' + list( nones ) + ( nones.some( ( p ) => p.positions ) ? ' (in a position entry)' : '' ) + ' to mean "none", the JS stores `' + nones[ 0 ].none + '`.' );
	}
	const entry = '-   **0-based indices** (CONVENTIONS S12). ' + said.join( ' ' ) + ' The reference notes for each argument use the reference\'s 1-based indices.';
	const at = notes.indexOf( HEAD );
	if ( at < 0 ) {
		return ( notes ? notes + '\n\n' : '' ) + HEAD + '\n\n' + entry;
	}
	const start = at + HEAD.length;
	return notes.slice( 0, start ) + '\n\n' + entry + '\n' + notes.slice( start ).replace( /^\s*\n/, '' );
}

/**
* Builds a human/agent-readable shape string from a spec parameter.
*
* @private
* @param {Object} sp - spec parameter
* @returns {(string|null)} shape
*/
function shapeOf( sp ) {
	if ( !sp ) {
		return null;
	}
	if ( sp.rows || sp.cols ) {
		// A compound extent gets parentheses (`(kl + ku + 1) × N`); an unknown one reads `?`.
		const wrap = ( e ) => {
			if ( e === null || e === undefined || e === 'null' ) {
				return '?';
			}
			return ( /[?:]|\s[-+*/]\s/.test( e ) ? '(' + e + ')' : e );
		};
		return wrap( sp.rows ? expr( sp.rows ) : null ) + ' × ' + wrap( sp.cols ? expr( sp.cols ) : null );
	}
	if ( sp.minLength ) {
		return '≥ ' + expr( sp.minLength );
	}
	if ( sp.length ) {
		return expr( sp.length );
	}
	return null;
}


/**
* Rebuilds the full Fortran signature (the spec keeps only the statement's first line).
*
* @private
* @param {Object} spec - routine spec
* @returns {string} signature
*/
function fortranSignature( spec ) {
	const head = ( spec.signature || '' ).split( '(' )[ 0 ].trim();
	const args = spec.params.filter( ( p ) => p.fortran && p.position ).sort( ( a, b ) => a.position - b.position ).map( ( p ) => p.fortran );
	return head + '( ' + args.join( ', ' ) + ' )';
}


// MAIN //

/**
* Builds the IR for one signature (layout wrapper, strided or ndarray).
*
* @private
* @param {Object} ctx - routine context
* @param {string} kind - `'layout'`, `'strided'` or `'ndarray'`
* @param {string} file - repo-relative source path
* @param {string} fname - function name in that file
* @returns {(Object|null)} signature IR
*/
function signature( ctx, kind, file, fname ) {
	const src = read( join( ROOT, file ) );
	if ( !src ) {
		return null;
	}
	const fd = functionDoc( src, fname );
	if ( !fd ) {
		ctx.health.push({ 'code': 'no-jsdoc', 'where': file, 'message': 'no JSDoc block found above `function ' + fname + '`' });
		return null;
	}
	const doc = parseDoc( fd.comment );
	const tags = doc.tags || [];
	const ptags = new Map( tags.filter( ( t ) => t.title === 'param' ).map( ( t ) => [ t.name, t ] ) );

	// Arrays, for grouping strides/offsets/LDs with their operand:
	const arrays = new Map();
	for ( const name of fd.params ) {
		const t = typeString( ptags.get( name ) && ptags.get( name ).type ) || '';
		const sp = ctx.specByName.get( name.toLowerCase() );
		if ( /Array$/.test( t ) || ( sp && ARRAY_ROLES.has( sp.role ) ) ) {
			arrays.set( name.toLowerCase(), name );
		}
	}

	const params = fd.params.map( ( name ) => {
		const tag = ptags.get( name );
		const sp = ctx.specByName.get( name.toLowerCase() ) || null;
		const op = operandOf( name, arrays );
		const type = typeString( tag && tag.type );
		const p = {
			name,
			type,
			'description': tag ? ( tag.description || '' ) : '',
			'optional': !!( tag && tag.type && tag.type.type === 'OptionalType' ),
			'default': ( tag && tag.default !== undefined ) ? tag.default : null,
			'role': sp ? sp.role : ( op ? op.aux : null ),
			'intent': sp ? sp.intent : ( op ? 'in' : null ),
			'dtype': sp ? sp.dtype : null,
			'shape': shapeOf( sp ),
			'fortran': sp ? sp.fortran : null,
			'reference': ( sp && sp.reference ) || null,
			'operand': ( op && !arrays.has( name.toLowerCase() ) ) ? op.operand : null,
			'aux': ( op && !arrays.has( name.toLowerCase() ) ) ? op.aux : null,
			'values': null,
			'constraints': []
		};
		if ( !sp && name === 'order' ) {
			p.role = 'layout';
			p.intent = 'in';
			p.values = [ 'row-major', 'column-major' ];
		}
		if ( sp && sp.format ) {
			p.format = sp.format;
		}
		if ( sp && sp.ld ) {
			p.ld = sp.ld;
		}
		// Argument checks from the spec (derived from the Fortran INFO checks):
		for ( const c of ctx.checksByParam.get( ( sp && sp.fortran ) || '' ) || [] ) {
			if ( c.kind === 'enum' ) {
				p.values = c.values;
			} else if ( c.kind === 'nonnegative' ) {
				p.constraints.push({ 'kind': 'nonnegative', 'label': 'requires', 'text': name + ' ≥ 0' });
			} else if ( c.kind === 'nonzero' ) {
				p.constraints.push({ 'kind': 'nonzero', 'label': 'requires', 'text': name + ' ≠ 0' });
			} else if ( c.kind === 'ld' ) {
				if ( kind === 'layout' ) {
					const cm = expr( c.min );
					p.constraints.push({ 'kind': 'ld', 'label': c.rowMajor ? 'column-major requires' : 'requires', 'text': name + ' ≥ ' + cm, 'layout': c.rowMajor ? 'column-major' : null });
					if ( c.rowMajor ) {
						const m = c.rowMajor.match( /^\s*\w+\s*<\s*(max\s*\([\s\S]*\))\s*$/ );
						p.constraints.push( m ? { 'kind': 'ld', 'label': 'row-major requires', 'text': name + ' ≥ ' + m[ 1 ], 'layout': 'row-major' } : { 'kind': 'ld', 'label': 'row-major rejects', 'text': c.rowMajor, 'layout': 'row-major' } );
					}
				}
			} else if ( c.kind === 'expr' && c.js ) {
				if ( kind === 'layout' || !/\bld[a-z]+\b/i.test( c.js ) ) {
					p.constraints.push({ 'kind': 'expr', 'label': 'rejects', 'text': c.js });
				}
			}
		}
		// Health checks (surface doc defects; see ticket 0002):
		if ( !tag ) {
			ctx.health.push({ 'code': 'param-undocumented', 'where': file, 'message': '`' + name + '` has no @param' });
		} else if ( H.isPlaceholderParam( name, p.description ) ) {
			ctx.health.push({ 'code': 'param-description-is-name', 'where': file, 'message': '`' + name + '` description just repeats its name' });
		}
		if ( kind !== 'ndarray' && sp && type && DTYPE_ARRAY[ sp.dtype ] && ARRAY_ROLES.has( sp.role ) && type.replace( /^\(|\|null\)$/g, '' ) !== DTYPE_ARRAY[ sp.dtype ] ) {
			ctx.health.push({ 'code': 'param-type-vs-spec', 'where': file, 'message': '`' + name + '` documented as `' + type + '`, spec says ' + sp.dtype + ' ' + sp.role });
		}
		return p;
	});
	for ( const name of ptags.keys() ) {
		if ( !fd.params.includes( name ) ) {
			ctx.health.push({ 'code': 'param-stale', 'where': file, 'message': '@param `' + name + '` is not a parameter of `' + fname + '`' });
		}
	}

	const ret = tags.find( ( t ) => t.title === 'returns' || t.title === 'return' );
	const rn = splitNamed( ret ? ret.description : '' );
	return {
		kind,
		'call': { 'strided': ctx.name + '.strided', 'ndarray': ndarrayIdent( ctx.name ) }[ kind ] || ctx.name,
		file,
		'description': doc.description || '',
		params,
		'returns': ret ? { 'type': typeString( ret.type ), 'name': rn.name, 'description': rn.description } : null,
		'throws': tags.filter( ( t ) => t.title === 'throws' ).map( ( t ) => ({ 'type': typeString( t.type ), 'description': t.description || '' }) ),
		'examples': tags.filter( ( t ) => t.title === 'example' ).map( ( t ) => t.description )
	};
}

/**
* Extracts the IR for one routine.
*
* @param {string} pkg - package (`blas`, `lapack`, `arpack`)
* @param {string} name - routine name
* @returns {Object} routine IR
*/
export function extractRoutine( pkg, name ) {
	const dir = join( 'lib', pkg, name );
	const spec = JSON.parse( read( join( ROOT, 'spec', name + '.json' ) ) || 'null' );
	const ctx = {
		name,
		'health': [],
		'specByName': new Map(),
		'checksByParam': new Map()
	};
	for ( const sp of ( spec ? spec.params : [] ) ) {
		ctx.specByName.set( sp.name.toLowerCase(), sp );
	}
	for ( const c of ( spec ? spec.checks || [] : [] ) ) {
		const list = ctx.checksByParam.get( c.param ) || [];
		list.push( c );
		ctx.checksByParam.set( c.param, list );
	}

	// Module doc (summary + examples):
	const indexSrc = read( join( ROOT, dir, 'lib', 'index.js' ) ) || '';
	const mdoc = parseDoc( moduleDoc( indexSrc.replace( /^[\s\S]*?@license[\s\S]*?\*\//, '' ) ) );
	const moduleExamples = ( mdoc.tags || [] ).filter( ( t ) => t.title === 'example' ).map( ( t ) => t.description );

	// Layout wrapper: whatever `lib/index.js` default-exports (ticket 0124).
	const ident = exportedIdent( indexSrc );
	const wrapperFile = ident ? importedFile( indexSrc, ident ) : null;
	const signatures = [];
	if ( wrapperFile && wrapperFile !== 'strided' ) {
		const wsrc = read( join( ROOT, dir, 'lib', wrapperFile + '.js' ) ) || '';
		const s = signature( ctx, 'layout', join( dir, 'lib', wrapperFile + '.js' ), exportedIdent( wsrc ) || name );
		if ( s ) {
			signatures.push( s );
		}
	}
	const nsrc = read( join( ROOT, dir, 'lib', 'strided.js' ) ) || '';
	const ns = signature( ctx, 'strided', join( dir, 'lib', 'strided.js' ), exportedIdent( nsrc ) || name );
	if ( ns ) {
		if ( !wrapperFile || wrapperFile === 'strided' ) {
			ns.call = name;
		}
		signatures.push( ns );
	}
	// ndarray-object form, where bin/gen-ndarray.mjs generated one (ticket 0111):
	const ndFile = join( dir, 'lib', 'ndarray.js' );
	const ndSrc = read( join( ROOT, ndFile ) );
	if ( ndSrc ) {
		const nd = signature( ctx, 'ndarray', ndFile, exportedIdent( ndSrc ) || name );
		if ( nd ) {
			// The generated first paragraph restates the routine summary (", taking and
			// returning stdlib ndarrays"); the rest says how the form differs.
			nd.description = nd.description.replace( /^[^\n]*taking and returning stdlib ndarrays\.\s*(\n\s*\n|$)/, '' ).trim();
			const key = './' + pkg + '/' + name + '/ndarray';
			nd.importPath = ( PACKAGE_JSON.exports && PACKAGE_JSON.exports[ key ] ) ? PACKAGE_JSON.name + key.slice( 1 ) : null;
			if ( !nd.importPath ) {
				ctx.health.push({ 'code': 'ndarray-unexported', 'where': ndFile, 'message': 'lib/ndarray.js exists but `' + key + '` is not in the package exports' });
			}
			signatures.push( nd );
		}
	}

	const pkgJson = JSON.parse( read( join( ROOT, dir, 'package.json' ) ) || '{}' );
	let description = ( mdoc.description || '' ).trim() || signatures.map( ( s ) => s.description.trim() ).find( Boolean ) || '';
	if ( !description ) {
		ctx.health.push({ 'code': 'no-summary', 'where': dir, 'message': 'no description in the JSDoc of lib/index.js, the wrapper or strided.js (fell back to package.json)' });
		description = pkgJson.description || '';
	}
	// Module JSDoc may carry a `## Notes` part (usage facts specific to this translation).
	let notes = '';
	const ni = description.search( /^## Notes\s*$/m );
	if ( ni >= 0 ) {
		notes = description.slice( ni ).replace( /^## Notes\s*\n/, '' ).trim();
		description = description.slice( 0, ni ).trim();
	}
	notes = withIndexBaseNote( notes, spec );
	const summary = firstSentence( description );
	const sp = H.summaryProblem({ description, 'tags': [] }, name );
	if ( sp ) {
		ctx.health.push({ 'code': 'summary', 'where': dir, 'message': sp });
	}
	const examples = moduleExamples.concat( ...signatures.map( ( s ) => s.examples ) );
	if ( examples.length === 0 ) {
		ctx.health.push({ 'code': 'no-example', 'where': dir, 'message': 'no @example anywhere in lib/' });
	} else if ( examples.some( ( e ) => H.exampleProblem( e ) ) ) {
		ctx.health.push({ 'code': 'example-commonjs', 'where': dir, 'message': '@example uses CommonJS `require`; the package is ESM' });
	}
	if ( !spec ) {
		ctx.health.push({ 'code': 'no-spec', 'where': 'spec/' + name + '.json', 'message': 'no spec; intents, shapes and checks are unavailable' });
	}

	// Call graph from base.js imports:
	const baseSrc = read( join( ROOT, dir, 'lib', 'base.js' ) ) || '';
	const uses = [ ...new Set( [ ...baseSrc.matchAll( /from\s+'[./]*(?:(?:blas|lapack|arpack)\/)?(\w+)\/lib\/(?:base|strided|main|index)\.js'/g ) ].map( ( m ) => m[ 1 ] ).filter( ( n ) => n !== name ) ) ].sort();

	// The reference's routine-level documentation (Purpose, Further Details, ...), from
	// data/fortran-routine-docs.json; omitted when it only restates the summary.
	let reference = null;
	if ( ROUTINE_DOCS[ name ] ) {
		const notes = referenceNotes( name, ROUTINE_DOCS[ name ] );
		if ( notes.substantive ) {
			reference = { 'source': notes.rel, 'markdown': notes.markdown.replace( /^## [^\n]*\n/, '' ).trim() };
		}
	}

	// The runnable example (examples/index.js, run by bin/examples-smoke.sh), license header
	// dropped and the relative import replaced by the package path.
	let exampleFile = read( join( ROOT, dir, 'examples', 'index.js' ) );
	if ( exampleFile ) {
		exampleFile = exampleFile.replace( /^\/\*\*[\s\S]*?@license[\s\S]*?\*\/\s*/, '' )
			.replace( /(['"])\.\/\.\.\/lib(?:\/index\.js)?\1/g, '\'' + PACKAGE_JSON.name + '/' + pkg + '/' + name + '\'' )
			.trim();
	}

	// The worked example (docs/worked-example.md): prose, KaTeX math and runnable
	// ```js blocks, shown after the API docs (bin/docs/run-examples.js --worked runs it).
	const worked = ( read( join( ROOT, dir, 'docs', 'worked-example.md' ) ) || '' ).trim();

	const exportKey = './' + pkg + '/' + name;
	return {
		name,
		'package': pkg,
		'path': dir,
		'importPath': PACKAGE_JSON.exports && PACKAGE_JSON.exports[ exportKey ] ? PACKAGE_JSON.name + '/' + pkg + '/' + name : null,
		summary,
		description,
		'precision': precision( name ),
		'group': classify( pkg, name, spec ),
		'stem': stem( name ),
		'fortran': spec ? { 'signature': fortranSignature( spec ), 'kind': spec.kind } : null,
		reference,
		'referenceSource': ROUTINE_DOCS[ name ] ? ROUTINE_DOCS[ name ].source : null,
		notes,
		worked,
		exampleFile,
		'returns': spec ? spec.returns : null,
		'infoReference': spec ? ( ( spec.params.find( ( q ) => q.role === 'info' ) || {} ).reference || null ) : null,
		'quickReturn': spec ? ( spec.quickReturn || [] ).map( ( q ) => q.js || q.fortran ) : [],
		signatures,
		examples,
		uses,
		'usedBy': [],
		'siblings': [],
		'health': ctx.health
	};
}

/**
* Extracts the IR for every routine under `lib/<pkg>/`.
*
* @param {Object} [opts] - options
* @param {Array<string>} [opts.only] - restrict to these routine names
* @returns {Array<Object>} routine IRs, sorted by name
*/
export function extractAll( opts = {} ) {
	const out = [];
	for ( const pkg of [ 'blas', 'lapack', 'arpack' ] ) {
		const base = join( ROOT, 'lib', pkg );
		if ( !existsSync( base ) ) {
			continue;
		}
		for ( const name of readdirSync( base ).sort() ) {
			if ( opts.only && !opts.only.includes( name ) ) {
				continue;
			}
			if ( existsSync( join( base, name, 'lib', 'index.js' ) ) ) {
				out.push( extractRoutine( pkg, name ) );
			}
		}
	}
	// Cross-links: reverse call graph and precision siblings.
	const byName = new Map( out.map( ( r ) => [ r.name, r ] ) );
	const byStem = new Map();
	for ( const r of out ) {
		r.uses = r.uses.filter( ( u ) => byName.has( u ) );
		for ( const u of r.uses ) {
			byName.get( u ).usedBy.push( r.name );
		}
		const k = r.package + ':' + r.stem;
		byStem.set( k, ( byStem.get( k ) || [] ).concat( r.name ) );
	}
	for ( const r of out ) {
		r.siblings = byStem.get( r.package + ':' + r.stem ).filter( ( n ) => n !== r.name );
		r.usedBy.sort();
	}
	return out;
}

export { ROOT, PACKAGE_JSON };

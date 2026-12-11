/**
* Renders one routine's reference page (HTML) and its Markdown twin.
*
* @module bin/docs/render/routine
*/

import { esc, inline, markdown, markdownMath, codeBlock, signatureHTML, signatureText, groupParams, intentLabel, returnLabel, page } from './common.js';
import { posix } from 'node:path';
import { PACKAGES } from '../taxonomy.js';
import REF from '../../lib/reference.cjs';

const SIG_TITLES = {
	'layout': 'Layout API',
	'strided': 'Strided API',
	'ndarray': 'ndarray API'
};
const SIG_BLURBS = {
	'layout': 'Takes a storage layout (`order`) and leading dimensions, like CBLAS/LAPACKE.',
	'strided': 'Takes explicit strides and offsets for every array. Use it for views, sub-matrices and non-unit strides.',
	'ndarray': 'Takes and returns [stdlib ndarrays](https://github.com/stdlib-js/ndarray-ctor); imported from the `/ndarray` subpath.'
};
// Parameter anchor prefixes, distinct per signature on one page.
const SIG_PREFIX = {
	'layout': 'p-',
	'strided': 'nd-',
	'ndarray': 'nda-'
};

function sigImport( sig ) {
	return sig.importPath ? 'import ' + sig.call + ' from \'' + sig.importPath + '\';' : '';
}
const RETURN_KINDS = {
	'info': 'An `info` status code: `0` on success. A positive value reports a numerical condition such as a singular pivot or a failure to converge (see the description). `info` keeps the reference\'s values, so a row, column or element it names (`INFO = i` below) is 1-based, as in the reference, even where index arguments are 0-based (CONVENTIONS S12).',
	'value': 'The computed value.',
	'array': 'The output array (also modified in place).',
	'none': 'Nothing; results are written to the output arguments.'
};

function link( root, r ) {
	return root + 'reference/' + r.package + '/' + r.name + '.html';
}

function routineLinks( names, byName, root ) {
	return names.map( ( n ) => {
		const r = byName.get( n );
		return r ? '<a class="chip-link" href="' + link( root, r ) + '" title="' + esc( r.summary ) + '"><code>' + esc( n ) + '</code></a>' : '<code>' + esc( n ) + '</code>';
	}).join( ' ' );
}

function paramRow( p, prefix ) {
	const sub = !!p.operand;
	const meta = [];
	const extras = [];
	if ( p.shape && p.shape.length <= 18 ) {
		meta.push( '<span class="p-shape" title="logical shape (from spec)">' + esc( p.shape ) + '</span>' );
	} else if ( p.shape ) {
		extras.push( '<div class="p-constraint"><span class="p-label">shape</span> <code>' + esc( p.shape ) + '</code></div>' );
	}
	if ( p.format ) {
		meta.push( '<span class="p-shape">' + esc( p.format ) + ' storage</span>' );
	}
	if ( p.optional ) {
		extras.push( '<div class="p-constraint"><span class="p-label">optional</span>' + ( p.default !== null ? ' default <code>' + esc( p.default ) + '</code>' : '' ) + '</div>' );
	}
	if ( p.values ) {
		extras.push( '<div class="p-values"><span class="p-label">One of</span> ' + p.values.map( ( v ) => '<code class="val">\'' + esc( v ) + '\'</code>' ).join( ' ' ) + '</div>' );
	}
	for ( const c of p.constraints ) {
		extras.push( '<div class="p-constraint"><span class="p-label">' + esc( c.label ) + '</span> <code>' + esc( c.text ) + '</code></div>' );
	}
	return '<tr id="' + prefix + esc( p.name ) + '" class="' + ( sub ? 'p-sub' : 'p-main' ) + '">' +
		'<td class="p-name"><a class="anchor" href="#' + prefix + esc( p.name ) + '"><code>' + esc( p.name ) + '</code></a>' + ( meta.length ? '<div class="p-meta">' + meta.join( '' ) + '</div>' : '' ) + '</td>' +
		'<td class="p-type"><code>' + esc( displayType( p.type ) || '—' ) + '</code></td>' +
		'<td class="p-intent">' + ( p.intent && !sub ? '<span class="intent intent-' + esc( p.intent ) + '">' + intentLabel( p.intent ) + '</span>' : '' ) + '</td>' +
		'<td class="p-desc">' + inline( p.description ) + extras.join( '' ) + ( p.reference && !sub ? '<details class="p-ref"><summary>Reference</summary>' + markdownMath( p.reference ) + '</details>' : '' ) + '</td>' +
		'</tr>';
}

function norm( s ) {
	return ( s || '' ).replace( /\s+/g, ' ' ).trim();
}

function signatureSection( sig, routineDescription ) {
	const id = 'sig-' + sig.kind;
	const prefix = SIG_PREFIX[ sig.kind ] || 'p-';
	const rows = groupParams( sig.params ).map( ( g ) => '<tbody class="p-group">' + g.map( ( p ) => paramRow( p, prefix ) ).join( '' ) + '</tbody>' ).join( '' );
	let html = '<section class="signature" id="' + id + '">';
	html += '<h2><a class="anchor" href="#' + id + '">' + SIG_TITLES[ sig.kind ] + '</a></h2>';
	html += '<p class="sig-blurb">' + inline( SIG_BLURBS[ sig.kind ] ) + '</p>';
	if ( sigImport( sig ) ) {
		html += codeBlock( sigImport( sig ) );
	}
	html += signatureHTML( sig, prefix );
	if ( sig.description && norm( sig.description ) !== norm( routineDescription ) ) {
		html += '<div class="sig-desc">' + markdown( sig.description ) + '</div>';
	}
	html += '<h3>Parameters</h3>';
	if ( sig.kind === 'strided' && sig.params.some( ( p ) => p.shape && p.shape.includes( '×' ) ) ) {
		html += '<p class="sig-note">Matrix shapes are logical (rows × columns). The reference\'s leading dimension (<code>LDA</code>, …) is replaced by the two strides and the offset.</p>';
	}
	if ( sig.params.some( ( p ) => p.reference ) ) {
		html += '<p class="sig-note">“Reference” expands the reference implementation\'s own documentation of an argument; its indices are 1-based.</p>';
	}
	html += '<div class="table-wrap"><table class="params"><thead><tr><th>Name</th><th>Type</th><th>Intent</th><th>Description</th></tr></thead>' + rows + '</table></div>';
	html += '<h3>Returns</h3>';
	html += sig.returns ? '<dl class="returns"><dt><code>' + esc( returnLabel( sig ) ) + '</code></dt><dd>' + inline( sig.returns.description ) + '</dd></dl>' : '<p class="muted">Nothing documented.</p>';
	if ( sig.throws.length ) {
		html += '<h3>Throws</h3><ul class="throws">' + sig.throws.map( ( t ) => '<li><code class="exc">' + esc( t.type ) + '</code> ' + inline( t.description ) + '</li>' ).join( '' ) + '</ul>';
	}
	html += '<p class="source-link"><a href="{{repo}}/blob/main/' + esc( sig.file ) + '">' + esc( sig.file ) + '</a></p>';
	html += '</section>';
	return html;
}

/**
* Renders a worked example (Markdown with KaTeX math and ```js blocks): the
* code blocks get the site's highlighting and copy button, the prose
* `markdownMath`. Links to other modules are written relative to the module
* directory, as the README needs (`../dgetrs`, `../../blas/ddot`); on the site
* they point at the routine pages.
*
* @private
* @param {string} src - Markdown
* @returns {string} HTML
*/
function workedHTML( src ) {
	src = src.replace( /\]\(\.\.\/(?:\.\.\/(\w+)\/)?(\w+)\/?\)/g, ( _, pkg, name ) => '](' + ( pkg ? '../' + pkg + '/' : '' ) + name + '.html)' );
	let html = '';
	let last = 0;
	for ( const m of src.matchAll( /^```(\w*)\n([\s\S]*?)\n```$/gm ) ) {
		html += markdownMath( src.slice( last, m.index ) );
		html += codeBlock( m[ 2 ], m[ 1 ] || 'js' );
		last = m.index + m[ 0 ].length;
	}
	return html + markdownMath( src.slice( last ) );
}

/**
* Renders the routine page.
*
* @param {Object} r - routine IR
* @param {Object} ctx - `{ site, byName, sidebar }`
* @returns {string} HTML
*/
export function routineHTML( r, ctx ) {
	const root = '../../';
	const pkg = PACKAGES[ r.package ];
	const groupHref = root + 'reference/' + r.package + '/index.html#' + r.group.key;
	const toc = [];
	let body = '';
	body += '<nav class="breadcrumb" aria-label="Breadcrumb"><a href="' + root + 'index.html">Reference</a><span>›</span><a href="' + root + 'reference/' + r.package + '/index.html">' + pkg.title + '</a><span>›</span><a href="' + groupHref + '">' + esc( r.group.label ) + '</a></nav>';
	body += '<header class="routine-head"><h1><code>' + esc( r.name ) + '</code></h1>';
	body += '<div class="badges"><span class="badge badge-pkg">' + pkg.title + '</span><span class="badge badge-prec-' + esc( r.precision ) + '">' + esc( r.precision ) + '</span><span class="badge">' + esc( r.group.label ) + '</span></div></header>';
	body += '<div class="lead">' + markdown( r.description ) + '</div>';

	toc.push([ 'import', 'Import' ]);
	body += '<section id="import"><h2 class="visually-hidden">Import</h2>';
	body += r.importPath ? codeBlock( 'import ' + r.name + ' from \'' + r.importPath + '\';' ) : '<p class="muted">Not exposed in the package <code>exports</code> map. Source: <code>' + esc( r.path ) + '/lib/index.js</code>.</p>';
	body += '<div class="alt-formats"><a href="' + r.name + '.md">Markdown</a><a href="' + r.name + '.json">JSON</a><a href="{{repo}}/tree/main/' + esc( r.path ) + '">Source</a></div>';
	body += '</section>';

	r.signatures.forEach( ( s ) => {
		toc.push([ 'sig-' + s.kind, SIG_TITLES[ s.kind ] ]);
		body += signatureSection( s, r.description );
	});

	if ( r.returns && RETURN_KINDS[ r.returns.kind ] && r.returns.kind === 'info' ) {
		toc.push([ 'status', 'Status codes' ]);
		body += '<section id="status"><h2><a class="anchor" href="#status">Status codes</a></h2><p>' + inline( RETURN_KINDS.info ) + ' Invalid arguments throw instead of returning a negative <code>info</code>.</p>';
		if ( r.infoReference ) {
			body += '<div class="info-ref"><p class="muted">The reference documents <code>INFO</code> as:</p>' + markdownMath( r.infoReference ) + '</div>';
		}
		if ( r.quickReturn.length ) {
			body += '<p>Returns immediately when ' + r.quickReturn.map( ( q ) => '<code>' + esc( q ) + '</code>' ).join( ' or ' ) + '.</p>';
		}
		body += '</section>';
	}

	if ( r.notes ) {
		toc.push([ 'notes', 'Notes' ]);
		body += '<section id="notes"><h2><a class="anchor" href="#notes">Notes</a></h2>' + markdownMath( r.notes ) + '</section>';
	}

	if ( r.worked ) {
		toc.push([ 'worked-example', 'Worked example' ]);
		body += '<section id="worked-example" class="worked-example"><h2><a class="anchor" href="#worked-example">Worked example</a></h2>' + workedHTML( r.worked ) + '</section>';
	}

	if ( r.exampleFile || r.examples.length ) {
		toc.push([ 'examples', 'Examples' ]);
		body += '<section id="examples"><h2><a class="anchor" href="#examples">Examples</a></h2>' + ( r.exampleFile ? codeBlock( r.exampleFile ) : r.examples.map( ( e ) => codeBlock( e ) ).join( '' ) ) + '</section>';
	}

	toc.push([ 'reference', 'Reference implementation' ]);
	body += '<section id="reference"><h2><a class="anchor" href="#reference">Reference implementation</a></h2>';
	body += r.fortran ? '<p>Translated from ' + esc( pkg.source ) + ':</p>' + codeBlock( r.fortran.signature, 'fortran' ) : '<p class="muted">No spec available.</p>';
	body += '</section>';

	if ( r.reference ) {
		toc.push([ 'reference-docs', 'Reference notes' ]);
		body += '<section id="reference-docs" class="reference-docs"><h2><a class="anchor" href="#reference-docs">Reference notes</a></h2>';
		body += markdownMath( r.reference.markdown );
		if ( r.reference.source ) {
			body += '<p class="muted">Generated by <code>bin/fortran-docs.mjs</code> from <code>' + esc( r.reference.source.replace( /^data\//, '' ) ) + '</code>.</p>';
		}
		body += '</section>';
	}

	if ( r.siblings.length || r.uses.length || r.usedBy.length ) {
		toc.push([ 'related', 'Related' ]);
		body += '<section id="related"><h2><a class="anchor" href="#related">Related</a></h2><dl class="related">';
		if ( r.siblings.length ) {
			body += '<dt>Other precisions</dt><dd>' + routineLinks( r.siblings, ctx.byName, root ) + '</dd>';
		}
		if ( r.uses.length ) {
			body += '<dt>Calls</dt><dd>' + routineLinks( r.uses, ctx.byName, root ) + '</dd>';
		}
		if ( r.usedBy.length ) {
			body += '<dt>Called by</dt><dd>' + routineLinks( r.usedBy, ctx.byName, root ) + '</dd>';
		}
		body += '</dl></section>';
	}

	const html = page({
		root,
		'title': r.name + ': ' + r.summary.replace( /`/g, '' ) + ' · ' + ctx.site.shortName,
		'description': r.summary.replace( /`/g, '' ),
		body,
		'sidebar': ctx.sidebar( r ),
		'toc': '<ul>' + toc.map( ( [ id, t ] ) => '<li><a href="#' + id + '">' + esc( t ) + '</a></li>' ).join( '' ) + '</ul>',
		'alternates': [ { 'type': 'text/markdown', 'href': r.name + '.md' }, { 'type': 'application/json', 'href': r.name + '.json' } ],
		'site': ctx.site,
		'section': r.package,
		'math': !!r.reference || !!r.infoReference || r.signatures.some( ( sg ) => sg.params.some( ( p ) => p.reference ) )
	});
	return html.replace( /\{\{repo\}\}/g, ctx.site.repo );
}

// Prose from JSDoc: `*` is multiplication (`alpha*A*x`, `A**T`), never emphasis, so it is
// escaped outside code spans.
function prose( s ) {
	return String( s == null ? '' : s ).split( /(`[^`]*`)/ ).map( ( part, i ) => ( i % 2 ? part : part.replace( /\*/g, '\\*' ) ) ).join( '' );
}

function mdCell( s ) {
	return String( s == null ? '' : s ).replace( /\s*\n\s*/g, ' ' ).replace( /\|/g, '\\|' );
}

// A JSDoc type for display: no optional marker (`=`), and a union without its
// parentheses, with spaces around `|` so it wraps between alternatives.
function displayType( type ) {
	return type ? type.replace( /=$/, '' ).replace( /^\((.*\|.*)\)$/, '$1' ).replace( /\|/g, ' | ' ) : '';
}

// Keeps a short math-like expression on one line in a narrow table cell:
// `max( 1, N )` → `max(1, N)`, and the spaces around operators become no-break spaces.
function tight( expr ) {
	return String( expr ).replace( /\(\s+/g, '(' ).replace( /\s+\)/g, ')' ).replace( / ([×≥≤=<>+*\-−]) /g, '\u00a0$1\u00a0' );
}

/**
* The three cells of a parameter-table row (README and agent page): name;
* type with the logical shape under it; description with the intent (when not
* plain input), the accepted values (when the description does not already
* name them) and the argument checks.
*
* @private
* @param {Object} p - signature parameter
* @returns {Array<string>} cells
*/
function paramCells( p ) {
	const name = ( p.operand ? '↳\u00a0' : '' ) + '`' + p.name + '`';
	let shape = '';
	if ( p.shape ) {
		// Matrices: `M × N`; 1-D arrays: the length (or its lower bound).
		shape = p.shape.includes( '×' ) ? tight( p.shape ) : 'length' + ( /^≥/.test( p.shape ) ? ' ' : '\u00a0' ) + tight( p.shape );
	}
	// A union reads (and wraps) best without its parentheses, with spaces around `|`.
	const t = displayType( p.type );
	const type = ( t ? '`' + mdCell( t ) + '`' : '' ) + ( shape ? '<br><sub>' + mdCell( shape ).replace( /</g, '&lt;' ) + '</sub>' : '' );
	// Sentence case, unless the description opens with code or a symbol.
	const desc = mdCell( prose( p.description || '' ) ).replace( /^[a-z]/, ( c ) => c.toUpperCase() );
	const lines = [];
	const intent = { 'out': '**out**', 'inout': '**in/out**' }[ p.intent ];
	lines.push( ( intent && !p.operand ? intent + ' · ' : '' ) + desc );
	if ( p.optional ) {
		lines.push( 'Optional' + ( p.default !== null ? ', default `' + mdCell( p.default ) + '`' : '' ) + '.' );
	}
	if ( p.values && !p.values.every( ( v ) => desc.includes( v ) ) ) {
		lines.push( 'One of ' + p.values.map( ( v ) => '`\'' + v + '\'`' ).join( ', ' ) + '.' );
	}
	for ( const c of p.constraints ) {
		lines.push( c.label.replace( /^./, ( x ) => x.toUpperCase() ) + ' `' + mdCell( tight( c.text ) ) + '`' + ( c.layout ? '' : '' ) );
	}
	return [ name, type, lines.filter( Boolean ).join( '<br>' ) ];
}

/**
* Markdown for the parts of a routine page, shared by the agent-facing `.md`
* page and the module README (`routineReadme`), so the two cannot drift.
*
* @private
* @param {Object} r - routine IR
* @param {Object} opts - `{ level }`: heading level of the signature sections
* @returns {Object} Markdown strings (empty when a part does not apply)
*/
function markdownParts( r, opts ) {
	const h = '#'.repeat( opts.level );
	const parts = {};

	// Extended description: the module JSDoc beyond its summary sentence.
	const desc = ( r.description || '' ).trim();
	const summary = ( r.summary || '' ).trim();
	parts.intro = desc.startsWith( summary ) ? desc.slice( summary.length ).trim() : ( desc !== summary ? desc : '' );

	parts.signatures = r.signatures.map( ( s ) => {
		const out = [];
		out.push( h + ' ' + SIG_TITLES[ s.kind ], '' );
		out.push( SIG_BLURBS[ s.kind ], '' );
		out.push( '```js', ...( sigImport( s ) ? [ sigImport( s ), '' ] : [] ), signatureText( s ), '```', '' );
		if ( s.description && norm( s.description ) !== norm( r.description ) ) {
			out.push( s.description.trim(), '' );
		}
		if ( s.kind === 'strided' && s.params.some( ( p ) => p.shape && p.shape.includes( '×' ) ) ) {
			out.push( 'Matrix shapes are logical (rows × columns). The reference\'s leading dimension (`LDA`, …) is replaced by the two strides and the offset.', '' );
		}
		out.push( '| Parameter | Type | Description |' );
		out.push( '|---|---|---|' );
		for ( const p of s.params ) {
			out.push( '| ' + paramCells( p ).join( ' | ' ) + ' |' );
		}
		out.push( '' );
		const refs = s.params.filter( ( p ) => p.reference && !p.operand );
		if ( refs.length ) {
			out.push( '<details>', '<summary>Reference notes for each argument (the reference implementation\'s own documentation; 1-based indices)</summary>', '' );
			for ( const p of refs ) {
				// Continuation lines are indented under the item, so nested lists and math stay inside it.
				const lines = p.reference.split( '\n' ).map( ( l ) => ( l ? '  ' + l : l ) );
				if ( /^\s*-   /.test( lines[ 0 ] ) ) {
					out.push( '- `' + p.name + '`:', '', ...lines );
				} else {
					out.push( '- `' + p.name + '`: ' + lines[ 0 ].trim(), ...lines.slice( 1 ) );
				}
			}
			out.push( '', '</details>', '' );
		}
		out.push( '**Returns** `' + returnLabel( s ) + '`' + ( s.returns && s.returns.description ? ': ' + mdCell( prose( s.returns.description ) ) : '' ), '' );
		if ( s.throws.length ) {
			out.push( '**Throws**', '' );
			for ( const t of s.throws ) {
				out.push( '- `' + t.type + '` ' + mdCell( prose( t.description ) ) );
			}
			out.push( '' );
		}
		return out.join( '\n' ).trim();
	});

	parts.status = '';
	if ( r.returns && r.returns.kind === 'info' ) {
		const out = [];
		out.push( RETURN_KINDS.info + ' Invalid arguments throw instead of returning a negative `info`.' + ( r.quickReturn.length ? ' Returns immediately when ' + r.quickReturn.map( ( q ) => '`' + q + '`' ).join( ' or ' ) + '.' : '' ) );
		if ( r.infoReference ) {
			out.push( '', 'The reference documents `INFO` as:', '', r.infoReference );
		}
		parts.status = out.join( '\n' );
	}

	parts.notes = ( r.notes || '' ).trim();
	parts.worked = ( r.worked || '' ).trim();
	parts.example = r.exampleFile ? '```js\n' + r.exampleFile + '\n```' : '';
	parts.snippets = r.examples.map( ( e ) => '```js\n' + e + '\n```' ).join( '\n\n' );
	parts.reference = r.reference ? r.reference.markdown : '';
	return parts;
}

/**
* Renders the routine as compact Markdown for agents.
*
* @param {Object} r - routine IR
* @param {Object} ctx - `{ site }`
* @returns {string} Markdown
*/
export function routineMarkdown( r, ctx ) {
	const parts = markdownParts( r, { 'level': 2 } );
	const out = [];
	out.push( '# ' + r.name, '' );
	out.push( '> ' + r.summary.replace( /\n/g, ' ' ), '' );
	out.push( '- package: ' + PACKAGES[ r.package ].title + ' · group: ' + r.group.label + ' · precision: ' + r.precision );
	if ( r.importPath ) {
		out.push( '- import: `import ' + r.name + ' from \'' + r.importPath + '\';`' );
	}
	if ( r.fortran ) {
		out.push( '- reference: `' + r.fortran.signature + '`' );
	}
	out.push( '- source: ' + ctx.site.repo + '/tree/main/' + r.path, '' );
	if ( parts.intro ) {
		out.push( parts.intro, '' );
	}
	for ( const sig of parts.signatures ) {
		out.push( sig, '' );
	}
	if ( parts.status ) {
		out.push( '## Status codes', '', parts.status, '' );
	}
	if ( parts.notes ) {
		out.push( '## Notes', '', parts.notes, '' );
	}
	if ( parts.worked ) {
		out.push( '## Worked example', '', parts.worked, '' );
	}
	if ( parts.example || parts.snippets ) {
		out.push( '## Examples', '', parts.example || parts.snippets, '' );
	}
	if ( parts.reference ) {
		out.push( '## Reference notes', '', parts.reference, '' );
	}
	const rel = [];
	if ( r.siblings.length ) {
		rel.push( '- other precisions: ' + r.siblings.join( ', ' ) );
	}
	if ( r.uses.length ) {
		rel.push( '- calls: ' + r.uses.join( ', ' ) );
	}
	if ( r.usedBy.length ) {
		rel.push( '- called by: ' + r.usedBy.join( ', ' ) );
	}
	if ( rel.length ) {
		out.push( '## Related', '', ...rel, '' );
	}
	return out.join( '\n' );
}

// The upstream file a reference source path names (data/lapack-<v>/SRC/x.f → SRC/x.f, data/lapack-<v>/BLAS/SRC/x.f → BLAS/SRC/x.f).
function upstreamURL( source ) {
	if ( !source ) {
		return null;
	}
	const prefix = REF.LAPACK_REL + '/';
	if ( source.indexOf( prefix ) !== 0 ) {
		return null;
	}
	return REF.UPSTREAM + source.slice( prefix.length );
}

/**
* Renders the module README.md: the routine page's content in the stdlib README
* section layout, generated from the same IR as the site (bin/docs/readme.js).
*
* @param {Object} r - routine IR
* @param {Object} ctx - `{ byName, packageName }`
* @returns {string} Markdown
*/
export function routineReadme( r, ctx ) {
	const parts = markdownParts( r, { 'level': 3 } );
	const lib = PACKAGES[ r.package ] ? ( r.package === 'blas' ? 'BLAS' : ( r.package === 'lapack' ? 'LAPACK' : r.package.toUpperCase() ) ) : r.package;
	const relLink = ( n ) => {
		const t = ctx.byName.get( n );
		if ( !t ) {
			return '`' + n + '`';
		}
		return '[`' + n + '`](' + posix.relative( r.path, t.path ) + ')';
	};
	const section = ( cls, body ) => [ '<section class="' + cls + '">', '', body.trim(), '', '</section>', '', '<!-- /.' + cls + ' -->', '' ];
	const out = [];
	out.push( '<!-- Generated by bin/docs/readme.js from this module\'s JSDoc, spec/' + r.name + '.json and data/; do not edit. Regenerate: node bin/docs/readme.js ' + r.path + ' -->', '' );
	out.push( '# ' + r.name, '' );
	out.push( '> ' + r.summary.replace( /\n/g, ' ' ), '' );
	if ( parts.intro ) {
		out.push( ...section( 'intro', parts.intro ) );
	}
	const usage = [ '## Usage', '', '```js', 'import ' + r.name.replace( /_(\w)/g, ( _, c ) => c.toUpperCase() ) + ' from \'' + ( r.importPath || ( ctx.packageName + '/' + r.package + '/' + r.name ) ) + '\';', '```', '' ];
	for ( const sig of parts.signatures ) {
		usage.push( sig, '' );
	}
	if ( parts.status ) {
		usage.push( '### Status codes', '', parts.status, '' );
	}
	out.push( ...section( 'usage', usage.join( '\n' ) ) );
	const upstream = upstreamURL( r.referenceSource );
	const notes = [ '## Notes', '' ];
	if ( upstream ) {
		notes.push( '-   `' + r.name + '()` corresponds to the reference ' + lib + ' routine [`' + r.name.toUpperCase() + '`](' + upstream + ').' );
	}
	if ( parts.notes ) {
		if ( notes.length > 2 && /^#/.test( parts.notes ) ) {
			notes.push( '' ); // a heading after the upstream bullet needs a blank line
		}
		notes.push( parts.notes );
	}
	if ( notes.length > 2 ) {
		out.push( ...section( 'notes', notes.join( '\n' ) ) );
	}
	if ( parts.worked ) {
		out.push( ...section( 'worked-example', '## Worked example\n\n' + parts.worked ) );
	}
	if ( parts.example || parts.snippets ) {
		out.push( ...section( 'examples', '## Examples\n\n' + ( parts.example || parts.snippets ) ) );
	}
	if ( parts.reference ) {
		out.push( ...section( 'reference-notes', '## Reference notes\n\n' + parts.reference ) );
	}
	const rel = [];
	if ( r.siblings.length ) {
		rel.push( '-   Other precisions: ' + r.siblings.map( relLink ).join( ', ' ) );
	}
	if ( r.uses.length ) {
		rel.push( '-   Calls: ' + r.uses.map( relLink ).join( ', ' ) );
	}
	if ( r.usedBy.length ) {
		rel.push( '-   Called by: ' + r.usedBy.map( relLink ).join( ', ' ) );
	}
	if ( rel.length ) {
		out.push( ...section( 'related', '## See also\n\n' + rel.join( '\n' ) ) );
	}
	return out.join( '\n' ).replace( /\n{3,}/g, '\n\n' ).trim() + '\n';
}

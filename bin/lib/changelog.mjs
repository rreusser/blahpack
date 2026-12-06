/**
* The changelog rules (CONVENTIONS R1–R3, docs/changelog.md), as pure
* functions of text so they can be tested without git. bin/changelog.mjs
* reads the files and the diff and calls them.
*
* - `lint( text )`: CHANGELOG.md has the shape docs/changelog.md describes.
* - `userFacing( files, basePkg, headPkg )`: which changed paths reach the
*   published package.
* - `optOut( body )`: the PR description's `Changelog: none — <reason>` line.
* - `prCheck( o )`: a PR that changes the published package adds an entry
*   under Unreleased, cuts a release, or opts out with a reason.
* - `release( text, version, date )`: Unreleased becomes `[version] - date`.
*/

const SECTIONS = [ 'Added', 'Changed', 'Deprecated', 'Removed', 'Fixed', 'Performance' ];
const VERSION_RE = /^## \[(\d+)\.(\d+)\.(\d+)\] - (\d{4}-\d{2}-\d{2})$/;

// Words that place an entry in the project's tooling rather than the package
// a user installs (R3). An entry describes what a caller sees; how it was
// found or checked does not belong in it.
const INTERNAL = [
	[ /\bticket\s+\d{4}\b/i, 'a ticket number' ],
	[ /\bCI\b/, 'CI' ],
	[ /\b(e?slint|linter|lint rule)\b/i, 'linting' ],
	[ /\bconformance\b/i, 'the conformance check' ],
	[ /\bcodemod/i, 'a codemod' ],
	[ /\bfixtures?\b/i, 'test fixtures' ],
	[ /\bharness\b/i, 'the validation harness' ],
	[ /\bmutants?\b/i, 'mutation testing' ],
	[ /(^|[\s`(])(bin|lint|test|spec|tickets)\/\S/, 'a repository tooling path' ],
	[ /\bbase\.js\b/, 'an internal file (name the routine instead)' ]
];

// Paths whose changes reach the published package (dist/, built from lib/).
const PATHS = [
	[ /^lib\/(blas|lapack|arpack)\/[^/]+\/lib\//, 'module code' ],
	[ /^lib\/[^/]+\.js$/, 'shared runtime code' ],
	[ /^index\.js$/, 'the package entry point' ],
	[ /^bin\/build-(esm|dist|types)\.mjs$/, 'the published build' ],
	[ /^types\//, 'the published type aliases' ],
	[ /^tsconfig\.types\.json$/, 'the published build' ]
];
const NOT = /(\.test\.[cm]?js|\/test\/)/;

// package.json fields a consumer sees.
const PKG_FIELDS = [ 'name', 'main', 'module', 'types', 'type', 'exports', 'files', 'bin', 'dependencies', 'peerDependencies', 'optionalDependencies', 'engines', 'sideEffects', 'license' ];

/**
* Parses a changelog into its `##` sections.
*
* @param {string} text - CHANGELOG.md
* @returns {Array<Object>} sections: `{ heading, line, version, date, body: [ { text, line } ] }`
*/
function parse( text ) {
	const out = [];
	let cur = null;
	text.split( '\n' ).forEach( ( t, i ) => {
		if ( /^## /.test( t ) ) {
			const m = VERSION_RE.exec( t );
			cur = { 'heading': t, 'line': i + 1, 'version': m ? [ +m[ 1 ], +m[ 2 ], +m[ 3 ] ] : null, 'date': m ? m[ 4 ] : null, 'body': [] };
			out.push( cur );
		} else if ( cur ) {
			cur.body.push( { 'text': t, 'line': i + 1 } );
		}
	});
	return out;
}

/**
* The entries of a section: each top-level list item with its continuation
* lines, joined.
*
* @param {Object} section - from `parse`
* @returns {Array<Object>} `{ text, line, sub }`
*/
function entries( section ) {
	const out = [];
	let sub = null;
	section.body.forEach( ( l ) => {
		const h = /^### (.*)$/.exec( l.text );
		if ( h ) {
			sub = h[ 1 ];
		} else if ( /^- /.test( l.text ) ) {
			out.push( { 'text': l.text.slice( 2 ), 'line': l.line, sub } );
		} else if ( /^\s+\S/.test( l.text ) && out.length ) {
			out[ out.length - 1 ].text += ' ' + l.text.trim();
		}
	});
	return out;
}

function cmp( a, b ) {
	return ( a[ 0 ] - b[ 0 ] ) || ( a[ 1 ] - b[ 1 ] ) || ( a[ 2 ] - b[ 2 ] );
}

/**
* Checks CHANGELOG.md's shape (R2) and its entries' wording (R3).
*
* @param {string} text - CHANGELOG.md
* @returns {Array<string>} problems, `line N: ...`
*/
function lint( text ) {
	const errs = [];
	const lines = text.split( '\n' );
	if ( lines[ 0 ] !== '# Changelog' ) {
		errs.push( 'line 1: the first line is `# Changelog`' );
	}
	const secs = parse( text );
	if ( !secs.length || secs[ 0 ].heading !== '## [Unreleased]' ) {
		errs.push( 'the first `##` section is `## [Unreleased]`' );
	}
	let prev = null;
	secs.forEach( ( s, k ) => {
		const at = 'line ' + s.line + ': ';
		if ( k > 0 ) {
			if ( !s.version ) {
				errs.push( at + '`' + s.heading + '`: a released section is `## [X.Y.Z] - YYYY-MM-DD` (only the first section is `## [Unreleased]`)' );
				return;
			}
			if ( prev && cmp( prev.version, s.version ) <= 0 ) {
				errs.push( at + s.version.join( '.' ) + ' is listed after ' + prev.version.join( '.' ) + ': newest release first' );
			}
			if ( prev && prev.date < s.date ) {
				errs.push( at + s.date + ' is later than the release above it (' + prev.date + ')' );
			}
			prev = s;
		}
		let sub = null;
		let subIndex = -1;
		let subEntries = 0;
		const closeSub = ( line ) => {
			if ( sub !== null && subEntries === 0 ) {
				errs.push( 'line ' + line + ': `### ' + sub + '` has no entries; remove the heading' );
			}
		};
		s.body.forEach( ( l ) => {
			const t = l.text;
			const h = /^###\s+(.*)$/.exec( t );
			if ( h ) {
				closeSub( l.line - 1 );
				const i = SECTIONS.indexOf( h[ 1 ] );
				if ( i < 0 ) {
					errs.push( 'line ' + l.line + ': `### ' + h[ 1 ] + '` is not one of ' + SECTIONS.join( ', ' ) );
				} else if ( i <= subIndex ) {
					errs.push( 'line ' + l.line + ': `### ' + h[ 1 ] + '` is out of order or repeated (order: ' + SECTIONS.join( ', ' ) + ')' );
				}
				sub = h[ 1 ];
				subIndex = Math.max( subIndex, i );
				subEntries = 0;
			} else if ( /^#/.test( t ) ) {
				errs.push( 'line ' + l.line + ': only `##` and `###` headings' );
			} else if ( /^- /.test( t ) ) {
				if ( sub === null ) {
					errs.push( 'line ' + l.line + ': an entry sits under a `###` heading (' + SECTIONS.join( ', ' ) + ')' );
				}
				subEntries += 1;
			} else if ( /^[*+] /.test( t ) ) {
				errs.push( 'line ' + l.line + ': entries are `- ` list items' );
			} else if ( t.trim() && !/^\s/.test( t ) && sub !== null ) {
				errs.push( 'line ' + l.line + ': text under `### ' + sub + '` is a `- ` entry or an indented continuation of one' );
			}
		});
		closeSub( s.body.length ? s.body[ s.body.length - 1 ].line : s.line );
		entries( s ).forEach( ( e ) => {
			INTERNAL.forEach( ( [ re, what ] ) => {
				if ( re.test( e.text ) ) {
					errs.push( 'line ' + e.line + ': the entry mentions ' + what + '; entries describe what a user of the package sees, not the project\'s tooling (R3)' );
				}
			});
		});
	});
	return errs;
}

/**
* The changed paths that reach the published package, with why.
*
* @param {Array<string>} files - changed paths, repository-relative
* @param {(string|null)} basePkg - package.json at the merge-base
* @param {(string|null)} headPkg - package.json now
* @returns {Array<string>} `path (why)`
*/
function userFacing( files, basePkg, headPkg ) {
	const out = [];
	files.forEach( ( f ) => {
		if ( NOT.test( f ) ) {
			return;
		}
		for ( const [ re, why ] of PATHS ) {
			if ( re.test( f ) ) {
				out.push( f + ' (' + why + ')' );
				return;
			}
		}
	});
	if ( files.includes( 'package.json' ) && basePkg !== null && headPkg !== null ) {
		const a = JSON.parse( basePkg );
		const b = JSON.parse( headPkg );
		PKG_FIELDS.forEach( ( k ) => {
			if ( JSON.stringify( a[ k ] ) !== JSON.stringify( b[ k ] ) ) {
				out.push( 'package.json `' + k + '`' );
			}
		});
	}
	return out;
}

/**
* The reason given by the PR description's opt-out line, if any:
* `Changelog: none — <reason>` (a dash, colon or parenthesis may stand for the
* em dash). The reason is required.
*
* @param {string} body - PR description
* @returns {(string|null)} the reason, '' when the line has none, or null when there is no line
*/
function optOut( body ) {
	const m = /^[ \t>*_-]*changelog\s*:\s*none\b(.*)$/im.exec( body || '' );
	if ( !m ) {
		return null;
	}
	return m[ 1 ].replace( /^[\s—–:(*_-]+/, '' ).replace( /[)\s*_]+$/, '' ).trim();
}

/**
* A PR's changelog obligation (R1).
*
* @param {Object} o - inputs
* @param {Array<string>} o.files - changed paths since the merge-base
* @param {(string|null)} o.baseLog - CHANGELOG.md at the merge-base
* @param {string} o.headLog - CHANGELOG.md now
* @param {(string|null)} o.basePkg - package.json at the merge-base
* @param {(string|null)} o.headPkg - package.json now
* @param {string} o.body - PR description ('' when unknown)
* @returns {Object} `{ ok, facing, added, released, reason, errs }`
*/
function prCheck( o ) {
	const facing = userFacing( o.files, o.basePkg, o.headPkg );
	const base = o.baseLog === null ? [] : parse( o.baseLog );
	const head = parse( o.headLog );
	const unreleased = ( secs ) => {
		const s = secs.find( ( x ) => x.heading === '## [Unreleased]' );
		return s ? entries( s ).map( ( e ) => e.sub + '\u0000' + e.text ) : [];
	};
	const before = new Set( unreleased( base ) );
	const added = unreleased( head ).filter( ( e ) => !before.has( e ) ).map( ( e ) => e.replace( '\u0000', ': ' ) );
	const known = new Set( base.filter( ( s ) => s.version ).map( ( s ) => s.heading ) );
	const released = head.filter( ( s ) => s.version && !known.has( s.heading ) ).map( ( s ) => s.version.join( '.' ) );
	const reason = optOut( o.body );
	const errs = [];
	if ( reason === '' ) {
		errs.push( 'the PR description says `Changelog: none` without a reason; write `Changelog: none — <why no user of the package would notice>`' );
	}
	const ok = errs.length === 0 && ( facing.length === 0 || added.length > 0 || released.length > 0 || ( reason !== null && reason.length > 0 ) );
	return { ok, facing, added, released, reason, errs };
}

/**
* Moves the Unreleased entries into a new release section.
*
* @param {string} text - CHANGELOG.md
* @param {string} version - `X.Y.Z`
* @param {string} date - `YYYY-MM-DD`
* @throws {Error} on a bad version, an empty Unreleased section, or a version not newer than the last release
* @returns {string} the new CHANGELOG.md
*/
function release( text, version, date ) {
	const v = /^(\d+)\.(\d+)\.(\d+)$/.exec( version );
	if ( !v ) {
		throw new Error( 'version is X.Y.Z, got `' + version + '`' );
	}
	if ( !/^\d{4}-\d{2}-\d{2}$/.test( date ) ) {
		throw new Error( 'date is YYYY-MM-DD, got `' + date + '`' );
	}
	const secs = parse( text );
	const un = secs.find( ( s ) => s.heading === '## [Unreleased]' );
	if ( !un || !entries( un ).length ) {
		throw new Error( 'nothing to release: `## [Unreleased]` has no entries' );
	}
	const last = secs.find( ( s ) => s.version );
	if ( last && cmp( [ +v[ 1 ], +v[ 2 ], +v[ 3 ] ], last.version ) <= 0 ) {
		throw new Error( version + ' is not newer than the last release, ' + last.version.join( '.' ) );
	}
	const lines = text.split( '\n' );
	lines.splice( un.line - 1, 1, '## [Unreleased]', '', '## [' + version + '] - ' + date );
	return lines.join( '\n' );
}

export { SECTIONS, INTERNAL, PATHS, PKG_FIELDS, parse, entries, lint, userFacing, optOut, prCheck, release };

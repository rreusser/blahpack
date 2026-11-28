#!/usr/bin/env node
'use strict';

// Problem tickets: tickets/NNNN-<slug>.md, one known problem each.
//
//   node bin/tickets.js [list] [open|resolved|all]   index (default: open)
//   node bin/tickets.js show <id>
//   node bin/tickets.js new "<problem statement>" [--area <area>]
//   node bin/tickets.js resolve <id> "<how it was resolved>"
//   node bin/tickets.js reopen <id> "<why>"
//   node bin/tickets.js check                         validate every ticket, and that every
//                                                     check and documented gap has one, and
//                                                     that no id collides with origin/main (CI)
//   node bin/tickets.js collisions [<rev>...]        ids created on the working tree (or on each
//                                                     <rev>) that origin/main also created; CI runs
//                                                     it on every open PR when main moves
//   node bin/tickets.js renumber <id> [<new id>]     move this branch's ticket to a free id and
//                                                     rewrite the references this branch added
//   PR_BODY=... node bin/tickets.js pr-body           every deferral in a PR description
//                                                     cites a ticket (CI)
//
// A ticket names a PROBLEM — a false or unenforced property of the library —
// not a task. "Argument counts are inconsistent" is a ticket; "Enforce argument
// counts" is not. `check` rejects titles that open with an imperative verb.
// See tickets/README.md.

var fs = require( 'fs' );
var path = require( 'path' );
var execFileSync = require( 'child_process' ).execFileSync;
var coverage = require( './tickets-coverage.js' );

var ROOT = path.join( __dirname, '..' );
var DIR = path.join( ROOT, 'tickets' );
var STATUSES = [ 'open', 'resolved' ];
var REQUIRED_SECTIONS = [ 'Problem', 'Evidence', 'Reproduce' ];

// The branch tickets are merged into. Ticket numbers are allocated past its
// highest id, and an id created on this branch that the base created too is a
// collision (ticket 0050). Override with TICKETS_BASE.
var BASE_REF = process.env.TICKETS_BASE || 'origin/main';

// Titles that start like a to-do item rather than a statement of a problem.
var IMPERATIVE = /^(add|adopt|audit|automate|build|clean|convert|create|enable|enforce|ensure|extend|fix|generate|implement|improve|investigate|make|migrate|move|refactor|remove|rename|replace|rewrite|switch|tighten|translate|turn|update|validate|verify|wire|write)\b/i;

function today() {
	return new Date().toISOString().slice( 0, 10 );
}

function slug( s ) {
	return s.toLowerCase().replace( /`/g, '' ).replace( /[^a-z0-9]+/g, '-' ).replace( /^-|-$/g, '' ).slice( 0, 60 ).replace( /-$/, '' );
}

function parse( file ) {
	var src = fs.readFileSync( path.join( DIR, file ), 'utf8' );
	var m = src.match( /^---\n([\s\S]*?)\n---\n([\s\S]*)$/ );
	var meta = {};
	if ( !m ) {
		return { 'file': file, 'meta': null, 'body': src, 'src': src };
	}
	m[ 1 ].split( '\n' ).forEach( function each( line ) {
		var kv = line.match( /^(\w+):\s*(.*)$/ );
		if ( kv ) {
			meta[ kv[ 1 ] ] = kv[ 2 ].trim();
		}
	});
	return { 'file': file, 'meta': meta, 'body': m[ 2 ], 'src': src };
}

function serialize( t ) {
	var keys = [ 'id', 'title', 'status', 'area', 'opened', 'resolved' ];
	var head = keys.filter( function f( k ) {
		return t.meta[ k ] !== void 0;
	}).map( function m( k ) {
		return k + ': ' + t.meta[ k ];
	});
	return '---\n' + head.join( '\n' ) + '\n---\n' + t.body;
}

function all() {
	if ( !fs.existsSync( DIR ) ) {
		return [];
	}
	return fs.readdirSync( DIR ).filter( function f( n ) {
		return /^\d{4}-.*\.md$/.test( n );
	}).sort().map( parse );
}

function find( id ) {
	var want = String( id ).padStart( 4, '0' );
	var t = all().filter( function f( x ) {
		return x.meta && x.meta.id === want;
	})[ 0 ];
	if ( !t ) {
		die( 'no ticket ' + want );
	}
	return t;
}

function die( msg ) {
	process.stderr.write( msg + '\n' );
	process.exit( 1 );
}

function write( t ) {
	fs.writeFileSync( path.join( DIR, t.file ), serialize( t ) );
}

// COMMANDS //

function list( which ) {
	var ts = all().filter( function f( t ) {
		return which === 'all' || ( t.meta && t.meta.status === which );
	});
	ts.forEach( function each( t ) {
		console.log( t.meta.id + '  ' + t.meta.status.padEnd( 8 ) + ' ' + ( t.meta.area || '' ).padEnd( 12 ) + ' ' + t.meta.title );
	});
	var counts = {};
	all().forEach( function c( t ) {
		var s = t.meta ? t.meta.status : 'invalid';
		counts[ s ] = ( counts[ s ] || 0 ) + 1;
	});
	console.log( '\n' + STATUSES.concat( [ 'invalid' ] ).filter( function f( s ) {
		return counts[ s ];
	}).map( function m( s ) {
		return counts[ s ] + ' ' + s;
	}).join( ', ' ) );
}

function git( args ) {
	try {
		return execFileSync( 'git', args, { 'cwd': ROOT, 'encoding': 'utf8', 'stdio': [ 'ignore', 'pipe', 'ignore' ] } );
	} catch ( e ) {
		return null;
	}
}

// Ticket file names at a git revision (null: the working tree), or null if
// the revision is unavailable (e.g. a shallow CI checkout without the base).
function filesAt( rev ) {
	var out;
	if ( !rev ) {
		return all().filter( function f( t ) {
			return t.meta && t.meta.id;
		}).map( function m( t ) {
			return t.file;
		});
	}
	out = git( [ 'ls-tree', '--name-only', rev, 'tickets/' ] );
	if ( out === null ) {
		return null;
	}
	return out.split( '\n' ).filter( function f( line ) {
		return /^tickets\/\d{4}-.*\.md$/.test( line );
	}).map( function m( line ) {
		return line.slice( 'tickets/'.length );
	});
}

// Ticket ids at a revision (null: the working tree), as { id: file }, or null
// if the revision is unavailable.
function idsAt( rev ) {
	var files = filesAt( rev );
	var ids = {};
	if ( files === null ) {
		return null;
	}
	files.forEach( function each( f ) {
		ids[ f.slice( 0, 4 ) ] = f;
	});
	return ids;
}

// Pairs of files that share an id at a revision (null: the working tree), as
// [ file, file ]; a branch that merged main after both took the id.
function duplicatesAt( rev ) {
	var seen = {};
	var out = [];
	( filesAt( rev ) || [] ).forEach( function each( f ) {
		var id = f.slice( 0, 4 );
		if ( seen[ id ] ) {
			out.push( [ seen[ id ], f ] );
		}
		seen[ id ] = f;
	});
	return out;
}

function treeIds() {
	return idsAt( null );
}

// Every local and fetched remote branch (and any other ref under refs/remotes,
// such as PR heads fetched with `git fetch origin '+refs/pull/*/head:refs/remotes/pr/*'`).
// Ids are taken past all of them, because a branch that has been pushed but not
// merged holds ids main does not have yet (ticket 0122).
function branchRefs() {
	var out = git( [ 'for-each-ref', '--format=%(refname)', 'refs/heads', 'refs/remotes' ] );
	if ( out === null ) {
		return [];
	}
	return out.split( '\n' ).filter( function f( r ) {
		return r && !/\/HEAD$/.test( r );
	});
}

// Ids in `head` that it created (absent at its merge-base with `rev`) and that
// `rev` also has under a different file. `headRev` names the revision `head`
// came from, for the merge-base; null means the working tree (HEAD).
function createdOnBoth( head, headRev, rev ) {
	var other = idsAt( rev );
	var mb;
	var fork;
	var out = [];
	if ( other === null ) {
		return null;
	}
	mb = git( [ 'merge-base', headRev || 'HEAD', rev ] );
	fork = ( mb === null ) ? {} : idsAt( mb.trim() ) || {};
	Object.keys( head ).sort().forEach( function each( id ) {
		if ( !fork[ id ] && other[ id ] && other[ id ] !== head[ id ] ) {
			out.push( { 'id': id, 'file': head[ id ], 'other': other[ id ], 'max': maxId( other ) } );
		}
	});
	return out;
}

// Collisions of a branch with the base branch (errors) and, for the working
// tree only, with every other branch that has been fetched (warnings: the
// branch that merges second renumbers, and which that is is not known yet).
// `rev` is a revision to check instead of the working tree. A per-branch check
// cannot see a branch that merged after its last CI run, so CI also runs this
// for every open PR whenever main moves (.github/workflows/tickets-main.yml,
// ticket 0122). Returns { errors, warnings }.
function collisions( rev ) {
	var head = rev ? idsAt( rev ) : treeIds();
	var errs = [];
	var warns = [];
	var hits;
	var self;
	if ( head === null ) {
		return { 'errors': [ 'ticket collisions: revision `' + rev + '` is not available' ], 'warnings': [] };
	}
	hits = createdOnBoth( head, rev, BASE_REF );
	if ( hits === null ) {
		if ( process.env.CI ) {
			return { 'errors': [ 'ticket collisions: base `' + BASE_REF + '` is not available; fetch it before `tickets.js check` (ticket 0050)' ], 'warnings': [] };
		}
		return { 'errors': [], 'warnings': [ 'warning: `' + BASE_REF + '` is not available, so ticket-number collisions with it were not checked (ticket 0050)' ] };
	}
	hits.forEach( function each( h ) {
		errs.push( ( rev ? rev + ': ' : '' ) + 'tickets/' + h.file + ': id ' + h.id + ' was also created on ' + BASE_REF + ' as tickets/' + h.other + '; renumber this branch\'s ticket (`node bin/tickets.js renumber ' + h.id + '`) (tickets 0050, 0122)' );
	});
	if ( rev ) {
		return { 'errors': errs, 'warnings': warns };
	}
	self = git( [ 'symbolic-ref', '-q', 'HEAD' ] );
	self = self ? self.trim() : '';
	branchRefs().forEach( function each( r ) {
		var near;
		if ( r === self || r === 'refs/remotes/' + BASE_REF || r === BASE_REF ) {
			return;
		}
		near = createdOnBoth( head, null, r ) || [];
		near.forEach( function w( h ) {
			warns.push( 'warning: tickets/' + h.file + ': id ' + h.id + ' was also created on ' + r.replace( /^refs\/(heads|remotes)\//, '' ) + ' as tickets/' + h.other + ', which has not merged; whichever merges second must renumber (ticket 0122)' );
		});
	});
	return { 'errors': errs, 'warnings': warns };
}

function maxId( ids ) {
	var n = Object.keys( ids ).map( Number );
	return String( n.length ? Math.max.apply( null, n ) : 0 ).padStart( 4, '0' );
}

// The next free id: one past the highest in the working tree, the base branch
// and every local and fetched branch (tickets 0050, 0122).
function nextId() {
	var ids = Object.keys( treeIds() ).map( Number );
	var base = idsAt( BASE_REF );
	if ( !base ) {
		console.error( 'warning: `' + BASE_REF + '` is not available; the new id may collide with tickets created there (ticket 0050)' );
	}
	branchRefs().concat( [ BASE_REF ] ).forEach( function each( r ) {
		ids = ids.concat( Object.keys( idsAt( r ) || {} ).map( Number ) );
	});
	return String( ( ids.length ? Math.max.apply( null, ids ) : 0 ) + 1 ).padStart( 4, '0' );
}

// Open tickets most like `text`, by TF-IDF cosine over each ticket's title
// (counted twice) and Problem section. A duplicate rarely shares the new
// title's words exactly (ticket 0101 duplicated 0049 and ranked it third), so
// `new` shows the closest few and asks for a reading, not a verdict.
var STOPWORDS = {};
'the a an and or of to in is are be by for on with that this from as at it its not no so but when where which than then their there they them has have had was were can only each every into does do one two'.split( ' ' ).forEach( function each( w ) {
	STOPWORDS[ w ] = true;
});

function words( text ) {
	return ( String( text ).toLowerCase().match( /[a-z][a-z0-9_]{2,}/g ) || [] ).filter( function f( w ) {
		return !STOPWORDS[ w ];
	});
}

function similar( text, n ) {
	var open = all().filter( function f( t ) {
		return t.meta && t.meta.status === 'open';
	});
	var docs = open.map( function m( t ) {
		var problem = ( t.body.split( '## Evidence' )[ 0 ].split( '## Problem' )[ 1 ] ) || '';
		return words( t.meta.title + ' ' + t.meta.title + ' ' + problem );
	});
	var df = {};
	docs.forEach( function each( d ) {
		Object.keys( d.reduce( function r( o, w ) {
			o[ w ] = true;
			return o;
		}, {} ) ).forEach( function c( w ) {
			df[ w ] = ( df[ w ] || 0 ) + 1;
		});
	});
	function vec( ws ) {
		var v = {};
		ws.forEach( function each( w ) {
			v[ w ] = ( v[ w ] || 0 ) + Math.log( ( docs.length + 1 ) / ( ( df[ w ] || 0 ) + 1 ) );
		});
		return v;
	}
	function cos( a, b ) {
		var d = 0;
		var na = 0;
		var nb = 0;
		Object.keys( a ).forEach( function each( k ) {
			na += a[ k ] * a[ k ];
			d += a[ k ] * ( b[ k ] || 0 );
		});
		Object.keys( b ).forEach( function each( k ) {
			nb += b[ k ] * b[ k ];
		});
		return ( na && nb ) ? d / Math.sqrt( na * nb ) : 0;
	}
	var q = vec( words( text ) );
	return open.map( function m( t, i ) {
		return { 'id': t.meta.id, 'title': t.meta.title, 'score': cos( q, vec( docs[ i ] ) ) };
	}).sort( function s( a, b ) {
		return b.score - a.score;
	}).slice( 0, n );
}

function create( title, area, reviewed ) {
	var problems = titleProblems( title );
	var near;
	if ( !reviewed ) {
		near = similar( title, 5 );
		die( 'Before opening a ticket, read the open tickets most like it; a known problem gets evidence on its ticket, not a second one (CONVENTIONS P5):\n' + near.map( function m( t ) {
			return '  ' + t.id + '  ' + t.score.toFixed( 2 ) + '  ' + t.title;
		}).join( '\n' ) + '\nIf none of them (nor any other open ticket: `node bin/tickets.js list`) is this problem, rerun with --reviewed.' );
	}
	var id = nextId();
	var t;
	if ( problems.length ) {
		die( problems.join( '\n' ) );
	}
	t = {
		'file': id + '-' + slug( title ) + '.md',
		'meta': { 'id': id, 'title': title, 'status': 'open', 'area': area || 'general', 'opened': today() },
		'body': '\n## Problem\n\nTODO: what is false or unenforced, and why it matters.\n\n## Evidence\n\nTODO: concrete instances (file:line, seeds, counts).\n\n## Reproduce\n\n```bash\nTODO: a command that shows the problem\n```\n'
	};
	write( t );
	console.log( path.relative( ROOT, path.join( DIR, t.file ) ) );
}

function resolve( id, note ) {
	var t = find( id );
	if ( !note ) {
		die( 'resolve needs a note saying how the problem was resolved (commit, check that now prevents it)' );
	}
	t.meta.status = 'resolved';
	t.meta.resolved = today();
	t.body = t.body.replace( /\n## Resolution\n[\s\S]*$/, '\n' ).replace( /\n*$/, '\n' ) + '\n## Resolution\n\n' + note + '\n';
	write( t );
	console.log( 'resolved ' + t.meta.id + ': ' + t.meta.title );
}

function reopen( id, why ) {
	var t = find( id );
	if ( !why ) {
		die( 'reopen needs a reason' );
	}
	t.meta.status = 'open';
	delete t.meta.resolved;
	t.body = t.body.replace( /\n*$/, '\n' ) + '\n## Reopened ' + today() + '\n\n' + why + '\n';
	write( t );
	console.log( 'reopened ' + t.meta.id + ': ' + t.meta.title );
}

function titleProblems( title ) {
	var out = [];
	if ( IMPERATIVE.test( title.trim() ) ) {
		out.push( 'title reads as a to-do ("' + title.split( ' ' )[ 0 ] + ' ..."); state the problem instead, e.g. "X is inconsistent" or "Nothing prevents X"' );
	}
	if ( title.length > 120 ) {
		out.push( 'title is longer than 120 characters' );
	}
	return out;
}

function check() {
	var errs = [];
	var seen = {};
	all().forEach( function each( t ) {
		var where = 'tickets/' + t.file;
		var m = t.meta;
		if ( !m ) {
			errs.push( where + ': missing --- front matter ---' );
			return;
		}
		[ 'id', 'title', 'status', 'area', 'opened' ].forEach( function req( k ) {
			if ( !m[ k ] ) {
				errs.push( where + ': missing `' + k + '`' );
			}
		});
		if ( m.id && t.file.indexOf( m.id + '-' ) !== 0 ) {
			errs.push( where + ': id ' + m.id + ' does not match the file name' );
		}
		if ( seen[ m.id ] ) {
			errs.push( where + ': duplicate id ' + m.id + ' (also ' + seen[ m.id ] + ')' );
		}
		seen[ m.id ] = t.file;
		if ( STATUSES.indexOf( m.status ) < 0 ) {
			errs.push( where + ': status must be one of ' + STATUSES.join( '|' ) );
		}
		titleProblems( m.title || '' ).forEach( function tp( p ) {
			errs.push( where + ': ' + p );
		});
		REQUIRED_SECTIONS.forEach( function sec( s ) {
			if ( !new RegExp( '^## ' + s + '\\s*$', 'm' ).test( t.body ) ) {
				errs.push( where + ': missing `## ' + s + '` section' );
			}
		});
		if ( /\bTODO:/.test( t.body ) ) {
			errs.push( where + ': unfilled TODO in body' );
		}
		if ( m.status === 'resolved' ) {
			if ( !m.resolved ) {
				errs.push( where + ': resolved ticket needs a `resolved` date' );
			}
			if ( !/^## Resolution\s*$/m.test( t.body ) ) {
				errs.push( where + ': resolved ticket needs a `## Resolution` section' );
			}
		}
	});
	// Coverage: every known gap has a ticket (CONVENTIONS P1).
	errs = errs.concat( coverage.checkRegistry( byId() ), coverage.checkArtifacts( byId() ), coverage.checkDocs( byId() ), coverage.checkCodeComments( byId() ) );
	var col = collisions();
	errs = errs.concat( col.errors );
	col.warnings.forEach( function w( x ) {
		console.error( x );
	});
	if ( errs.length ) {
		die( errs.join( '\n' ) + '\n\n' + errs.length + ' ticket problem(s)' );
	}
	console.log( 'tickets ok (' + all().length + '); every check is gated or ticketed, and every documented gap cites a ticket' );
}

function byId() {
	var out = {};
	all().forEach( function each( t ) {
		if ( t.meta ) {
			out[ t.meta.id ] = t;
		}
	});
	return out;
}

function prBody() {
	var body = ( process.env.PR_BODY !== void 0 ) ? process.env.PR_BODY : fs.readFileSync( 0, 'utf8' );
	var errs = coverage.prBody( body, byId() );
	if ( errs.length ) {
		die( errs.join( '\n' ) + '\n\nThe PR description defers work without a ticket. Open one (node bin/tickets.js new "<problem>") and cite it as `ticket NNNN` (CONVENTIONS P1).' );
	}
	console.log( 'PR description: every deferral cites a ticket' );
}

// Files the repository tracks or would track (untracked, not ignored).
function repoFiles() {
	var out = git( [ 'ls-files', '-co', '--exclude-standard' ] );
	return out ? out.split( '\n' ).filter( Boolean ) : [];
}

// Rewrites references to ticket `from` in `line` to `to`: `ticket NNNN`,
// `tickets NNNN, NNNN`, `tickets/NNNN-...` and `"ticket": "NNNN"`. Returns
// { line, range }, `range` true if an `NNNN–NNNN` range covers `from`; a
// range is left for a person to split.
function rewriteLine( line, from, to ) {
	var range = false;
	var out = line.replace( new RegExp( '\\b(tickets?/)' + from + '-', 'gi' ), '$1' + to + '-' );
	out = out.replace( new RegExp( '("ticket"\\s*:\\s*")' + from + '"', 'g' ), '$1' + to + '"' );
	out = out.replace( /\b(tickets?\s+)(\d{4}(?:(?:\s*(?:,|\/|&|and|or)\s*|\s*[–-]\s*)\d{4})*)/gi, function r( all, lead, list ) {
		return lead + list.replace( /(\d{4})(\s*[–-]\s*)(\d{4})|\d{4}/g, function n( tok, a, dash, b ) {
			if ( a ) {
				if ( Number( a ) <= Number( from ) && Number( from ) <= Number( b ) ) {
					range = true;
				}
				return tok;
			}
			return ( tok === from ) ? to : tok;
		});
	});
	return { 'line': out, 'range': range };
}

// Renumbers this branch's ticket `from` to `to` (default: the next free id)
// and rewrites its references in every repository file. Only lines this branch
// added are rewritten: a line that `BASE_REF`'s copy of the file also has
// refers to the base's ticket of that number (ticket 0122).
function renumber( fromArg, toArg ) {
	var from = String( fromArg || die( 'usage: renumber <id> [<new id>]' ) ).padStart( 4, '0' );
	var base = idsAt( BASE_REF ) || {};
	var mine = all().filter( function f( t ) {
		return t.meta && t.meta.id === from;
	});
	var to;
	var t;
	var oldFile;
	var changed = [];
	var ranges = [];
	if ( mine.length > 1 ) {
		mine = mine.filter( function f( x ) {
			return base[ from ] !== x.file;
		});
	}
	if ( mine.length !== 1 ) {
		die( mine.length ? 'more than one ticket ' + from + ' is new on this branch' : 'no ticket ' + from + ' on this branch' );
	}
	t = mine[ 0 ];
	if ( base[ from ] === t.file ) {
		die( 'tickets/' + t.file + ' is ' + BASE_REF + '\'s ticket ' + from + '; renumber the branch\'s ticket instead' );
	}
	to = toArg ? String( toArg ).padStart( 4, '0' ) : nextId();
	if ( !/^\d{4}$/.test( to ) || treeIds()[ to ] || base[ to ] ) {
		die( 'id ' + to + ' is taken or invalid' );
	}
	oldFile = t.file;
	t.meta.id = to;
	t.file = to + oldFile.slice( from.length );
	fs.renameSync( path.join( DIR, oldFile ), path.join( DIR, t.file ) );
	write( t );
	repoFiles().forEach( function each( rel ) {
		var abs = path.join( ROOT, rel );
		var src;
		var baseSrc;
		var keep = {};
		var out;
		var dirty = false;
		if ( rel === 'tickets/' + oldFile || !fs.existsSync( abs ) || !fs.statSync( abs ).isFile() ) {
			return;
		}
		src = fs.readFileSync( abs, 'utf8' );
		if ( src.indexOf( from ) < 0 || src.indexOf( '\0' ) >= 0 ) {
			return;
		}
		baseSrc = git( [ 'show', BASE_REF + ':' + rel ] );
		if ( baseSrc ) {
			baseSrc.split( '\n' ).forEach( function k( l ) {
				keep[ l ] = true;
			});
		}
		out = src.split( '\n' ).map( function m( line, i ) {
			var r;
			if ( keep[ line ] ) {
				return line;
			}
			r = rewriteLine( line, from, to );
			if ( r.range ) {
				ranges.push( rel + ':' + ( i + 1 ) );
			}
			dirty = dirty || r.line !== line;
			return r.line;
		}).join( '\n' );
		if ( dirty ) {
			fs.writeFileSync( abs, out );
			changed.push( rel );
		}
	});
	console.log( 'renumbered tickets/' + oldFile + ' -> tickets/' + t.file );
	changed.forEach( function each( f ) {
		console.log( '  rewrote references in ' + f );
	});
	ranges.forEach( function each( f ) {
		console.error( 'warning: ' + f + ': ' + from + ' lies inside an id range; split it by hand' );
	});
}

function collisionsCmd( revs ) {
	var errs = [];
	( revs.length ? revs : [ null ] ).forEach( function each( r ) {
		var c = collisions( r );
		// Two files with one id: a branch that merged main after both took it.
		// (`check` reports the working tree's duplicates itself.)
		duplicatesAt( r ).forEach( function dup( d ) {
			errs.push( ( r ? r + ': ' : '' ) + 'tickets/' + d[ 1 ] + ': id ' + d[ 0 ].slice( 0, 4 ) + ' is also tickets/' + d[ 0 ] + '; renumber the one that is not on ' + BASE_REF + ' (`node bin/tickets.js renumber ' + d[ 0 ].slice( 0, 4 ) + '`) (ticket 0122)' );
		});
		errs = errs.concat( c.errors );
		c.warnings.forEach( function w( x ) {
			console.error( x );
		});
	});
	if ( errs.length ) {
		die( errs.join( '\n' ) );
	}
	console.log( 'no ticket-id collisions with ' + BASE_REF );
}

// MAIN //

var argv = process.argv.slice( 2 );
var cmd = argv[ 0 ] || 'list';
var areaIdx = argv.indexOf( '--area' );
var area = ( areaIdx >= 0 ) ? argv.splice( areaIdx, 2 )[ 1 ] : null;
var reviewedIdx = argv.indexOf( '--reviewed' );
var reviewed = ( reviewedIdx >= 0 ) ? Boolean( argv.splice( reviewedIdx, 1 ) ) : false;

switch ( cmd ) {
case 'list':
	list( argv[ 1 ] || 'open' );
	break;
case 'open':
case 'resolved':
case 'all':
	list( cmd );
	break;
case 'show':
	process.stdout.write( find( argv[ 1 ] ).src );
	break;
case 'new':
	create( argv[ 1 ] || die( 'usage: new "<problem statement>" [--area <area>] [--reviewed]' ), area, reviewed );
	break;
case 'resolve':
	resolve( argv[ 1 ], argv.slice( 2 ).join( ' ' ) );
	break;
case 'reopen':
	reopen( argv[ 1 ], argv.slice( 2 ).join( ' ' ) );
	break;
case 'check':
	check();
	break;
case 'pr-body':
	prBody();
	break;
case 'collisions':
	collisionsCmd( argv.slice( 1 ) );
	break;
case 'renumber':
	renumber( argv[ 1 ], argv[ 2 ] );
	break;
default:
	die( 'unknown command ' + cmd + ' (list|open|resolved|all|show|new|resolve|reopen|check|pr-body|collisions|renumber)' );
}

#!/usr/bin/env bash

# Downloads, builds and installs a local static copy of the boost C++ libraries.
# If the zlib or bzip2 development files are missing on the system,
# then these are also downloaded, built and installed in the same prefix.
#
# All settings below can be overridden through environment variables, e.g.:
#   BOOST_VERSION=1.93.0 BOOST_INSTALL_PREFIX=$HOME/boost/boost-1.93.0 ./install_boost.sh
#
# BUILD_ZLIB / BUILD_BZIP2:
#   auto (default): build only if the system library cannot be found
#   yes           : always build a local copy
#   no            : never build a local copy

DEFAULT_BOOST_VERSION=1.93.0
DEFAULT_ZLIB_VERSION=1.4
DEFAULT_BZIP2_VERSION=1.0.8

: ${BOOST_VERSION:=$DEFAULT_BOOST_VERSION}
: ${BOOST_BUILD_OPTIONS:="-j4 --with-filesystem --with-iostreams --with-program_options --with-serialization --with-chrono --with-date_time --with-thread --with-system"}
: ${BOOST_BUILD_CXXFLAGS:="-O2"}
: ${BOOST_INSTALL_PREFIX:=$(pwd)/boost-$BOOST_VERSION}

: ${ZLIB_VERSION:=$DEFAULT_ZLIB_VERSION}
: ${BZIP2_VERSION:=$DEFAULT_BZIP2_VERSION}
: ${BUILD_ZLIB:=auto}
: ${BUILD_BZIP2:=auto}
: ${DEPS_BUILD_CFLAGS:="-O2 -fPIC"}

# SHA-256 checksums of the default versions; other versions are not verified
# unless the checksum is passed through the environment
if [ "$BOOST_VERSION" = "$DEFAULT_BOOST_VERSION" ]; then
	: ${BOOST_SHA256:=63439228b95bae035ca1c61c3e30fce9d85ffd1adb3ccb759ef99f017b9aa9c2}
fi
if [ "$ZLIB_VERSION" = "$DEFAULT_ZLIB_VERSION" ]; then
	: ${ZLIB_SHA256:=02dd159783677a749c04adbdd02b55b8a2bcc7e054f51b76b549199a916ad584}
fi
if [ "$BZIP2_VERSION" = "$DEFAULT_BZIP2_VERSION" ]; then
	: ${BZIP2_SHA256:=ab5a03176ee106d3f0fa90e381da478ddae405918153cca248e682cd0c4a2269}
fi

if [ ! -z "$BOOST_TOOLSET" ]; then
	BOOST_BUILD_OPTIONS="$BOOST_BUILD_OPTIONS toolset=$BOOST_TOOLSET"
fi

# C compiler used to test for and build zlib / bzip2
if [ -z "$CC" ]; then
	for c in cc gcc clang; do
		if command -v $c >/dev/null 2>&1; then
			CC=$c
			break
		fi
	done
fi

echo "Building boost version : $BOOST_VERSION"
echo "Installing in directory: $BOOST_INSTALL_PREFIX"
echo "Build options          : $BOOST_BUILD_OPTIONS"
echo "CXXFLAGS               : $BOOST_BUILD_CXXFLAGS"
if [ -f config.status ]; then
	CXXSTD1=`grep -o "\-std=c++[0-9a-zA-Z]*" config.status 2>/dev/null | sort -u`
	CXXSTD2=`echo $BOOST_BUILD_CXXFLAGS | grep -o "\-std=c++[0-9a-zA-Z]*"`
	if [ "$CXXSTD1" != "$CXXSTD2" ]; then
		echo "*** WARNING: detected use of $CXXSTD1 in config.status, add this flag to CXXFLAGS:"
		echo "***    BOOST_BUILD_CXXFLAGS=\"$BOOST_BUILD_CXXFLAGS $CXXSTD1\" $0"
	fi
fi
echo "Starting in 3 seconds..."
sleep 3

BOOST_DIRVERSION=`echo $BOOST_VERSION | tr . _`
BOOST_DIR=boost_$BOOST_DIRVERSION
BOOST_FILE=$BOOST_DIR.tar.gz

ZLIB_DIR=zlib-$ZLIB_VERSION
ZLIB_FILE=$ZLIB_DIR.tar.gz

BZIP2_DIR=bzip2-$BZIP2_VERSION
BZIP2_FILE=$BZIP2_DIR.tar.gz

function die
{
	echo "*** ERROR: $*"
	exit 1
}

# download URL $1 to file $2 using wget or curl
function download_file
{
	if command -v wget >/dev/null 2>&1; then
		wget "$1" -O "$2" && return 0
		echo "wget $1 failed"
	fi
	if command -v curl >/dev/null 2>&1; then
		curl -fL --retry 3 --connect-timeout 30 "$1" -o "$2" && return 0
		echo "curl $1 failed"
	fi
	if ! command -v wget >/dev/null 2>&1 && ! command -v curl >/dev/null 2>&1; then
		echo "Neither wget nor curl is available"
	fi
	rm -f "$2"
	return 1
}

# verify SHA-256 checksum $2 of file $1 (skipped if $2 is empty)
function check_sha256
{
	if [ -z "$2" ]; then
		return 0
	fi
	if command -v sha256sum >/dev/null 2>&1; then
		SUM=`sha256sum "$1" | cut -d' ' -f1`
	elif command -v shasum >/dev/null 2>&1; then
		SUM=`shasum -a 256 "$1" | cut -d' ' -f1`
	else
		echo "*** WARNING: no sha256sum or shasum found, cannot verify $1"
		return 0
	fi
	if [ "$SUM" != "$2" ]; then
		echo "$1 has SHA-256 $SUM, expected $2"
		return 1
	fi
	return 0
}

# test if file $1 exists, is a valid gzip file and has SHA-256 checksum $2
function test_tar_gz_file
{
	TGZ_FILE=$1
	if [ ! -f "$TGZ_FILE" ]; then
		return 1
	fi
	if ! gzip -t "$TGZ_FILE" || ! check_sha256 "$TGZ_FILE" "$2"; then
		echo "$TGZ_FILE corrupted"
		rm -f "$TGZ_FILE"
		return 2
	fi
	return 0
}

# retrieve_tar_gz_file FILE SHA256 URL...
# uses existing FILE if valid, otherwise tries each URL in turn
function retrieve_tar_gz_file
{
	TGZ_FILE=$1
	TGZ_SHA256=$2
	shift 2

	if test_tar_gz_file "$TGZ_FILE" "$TGZ_SHA256" ; then
		return 0
	fi
	for TGZ_URL in "$@"; do
		if download_file "$TGZ_URL" "$TGZ_FILE.tmp" ; then
			mv "$TGZ_FILE.tmp" "$TGZ_FILE"
			if test_tar_gz_file "$TGZ_FILE" "$TGZ_SHA256" ; then
				return 0
			fi
		fi
	done
	return 1
}

# extract tar.gz file $1 that is expected to contain directory $2
function extract_tar_gz_file
{
	if [ -d "$2" ]; then
		echo -n "Removing old directory $2..."
		rm -rf "$2"
		echo "done."
	fi
	tar -xzf "$1" || die "Cannot extract $1"
	if [ ! -d "$2" ]; then
		die "Expected directory $2 after extracting $1"
	fi
}

# test if C program on stdin compiles and links with library $1
function test_link_library
{
	if [ -z "$CC" ]; then
		return 1
	fi
	TESTDIR=`mktemp -d 2>/dev/null || mktemp -d -t install_boost`
	cat > "$TESTDIR/test.c"
	$CC $CPPFLAGS $CFLAGS "$TESTDIR/test.c" -o "$TESTDIR/test" $LDFLAGS -l$1 >/dev/null 2>&1
	RET=$?
	rm -rf "$TESTDIR"
	return $RET
}

function have_system_zlib
{
	test_link_library z <<EOF
#include <zlib.h>
int main(void) { z_stream s; s.zalloc = 0; s.zfree = 0; s.opaque = 0; return deflateInit(&s, 9) == Z_OK ? deflateEnd(&s) : 1; }
EOF
}

function have_system_bzip2
{
	test_link_library bz2 <<EOF
#include <stdio.h>
#include <bzlib.h>
int main(void) { bz_stream s; s.bzalloc = 0; s.bzfree = 0; s.opaque = 0; return BZ2_bzCompressInit(&s, 9, 0, 0) == BZ_OK ? BZ2_bzCompressEnd(&s) : 1; }
EOF
}

function build_zlib
{
	echo "Building zlib version  : $ZLIB_VERSION"
	retrieve_tar_gz_file $ZLIB_FILE "$ZLIB_SHA256" \
		https://zlib.net/$ZLIB_FILE \
		https://zlib.net/fossils/$ZLIB_FILE \
		https://github.com/madler/zlib/releases/download/v$ZLIB_VERSION/$ZLIB_FILE \
		|| die "Cannot find or download $ZLIB_FILE"
	extract_tar_gz_file $ZLIB_FILE $ZLIB_DIR
	( cd $ZLIB_DIR \
		&& CC="$CC" CFLAGS="$DEPS_BUILD_CFLAGS" ./configure --static --prefix="$BOOST_INSTALL_PREFIX" \
		&& make -j4 \
		&& make install \
	) || die "Building zlib failed!"
	rm -rf $ZLIB_DIR
}

function build_bzip2
{
	echo "Building bzip2 version : $BZIP2_VERSION"
	retrieve_tar_gz_file $BZIP2_FILE "$BZIP2_SHA256" \
		https://sourceware.org/pub/bzip2/$BZIP2_FILE \
		https://mirrors.kernel.org/sourceware/bzip2/$BZIP2_FILE \
		|| die "Cannot find or download $BZIP2_FILE"
	extract_tar_gz_file $BZIP2_FILE $BZIP2_DIR
	( cd $BZIP2_DIR \
		&& make -j4 libbz2.a CC="$CC" CFLAGS="$DEPS_BUILD_CFLAGS -D_FILE_OFFSET_BITS=64" \
		&& mkdir -p "$BOOST_INSTALL_PREFIX/include" "$BOOST_INSTALL_PREFIX/lib" \
		&& cp -f bzlib.h "$BOOST_INSTALL_PREFIX/include/" \
		&& cp -f libbz2.a "$BOOST_INSTALL_PREFIX/lib/" \
	) || die "Building bzip2 failed!"
	rm -rf $BZIP2_DIR
}

# build_dependency NAME MODE: decide whether to build a local copy of zlib or bzip2
function build_dependency
{
	case "$2" in
		yes)
			build_$1
			;;
		no)
			;;
		auto)
			if have_system_$1 ; then
				echo "Found system $1"
			else
				echo "System $1 not found: building local copy"
				build_$1
			fi
			;;
		*)
			die "Invalid value '$2' for BUILD_`echo $1 | tr a-z A-Z` (use auto, yes or no)"
			;;
	esac
}


# build zlib and bzip2 if necessary
build_dependency zlib "$BUILD_ZLIB"
build_dependency bzip2 "$BUILD_BZIP2"

# let boost iostreams use locally built zlib / bzip2
if [ -f "$BOOST_INSTALL_PREFIX/include/zlib.h" ]; then
	export ZLIB_INCLUDE="$BOOST_INSTALL_PREFIX/include"
	export ZLIB_LIBRARY_PATH="$BOOST_INSTALL_PREFIX/lib"
fi
if [ -f "$BOOST_INSTALL_PREFIX/include/bzlib.h" ]; then
	export BZIP2_INCLUDE="$BOOST_INSTALL_PREFIX/include"
	export BZIP2_LIBRARY_PATH="$BOOST_INSTALL_PREFIX/lib"
fi

# retrieve boost if necessary
retrieve_tar_gz_file $BOOST_FILE "$BOOST_SHA256" \
	https://archives.boost.io/release/$BOOST_VERSION/source/$BOOST_FILE \
	https://downloads.sourceforge.net/project/boost/boost/$BOOST_VERSION/$BOOST_FILE \
	|| die "Cannot find or download $BOOST_FILE"

# extract boost and go into boost directory
extract_tar_gz_file $BOOST_FILE $BOOST_DIR
cd $BOOST_DIR

# skip --with-<library> options for header-only libraries
# (e.g., boost system has no compiled library anymore since boost 1.89)
OPTIONS=""
for opt in $BOOST_BUILD_OPTIONS; do
	case "$opt" in
		--with-*)
			lib=${opt#--with-}
			if [ ! -d "libs/$lib/build" ]; then
				echo "Skipping $opt: no compiled library in boost $BOOST_VERSION"
				continue
			fi
			;;
	esac
	OPTIONS="$OPTIONS $opt"
done
BOOST_BUILD_OPTIONS=$OPTIONS

# bootstrap bjam build system for boost
./bootstrap.sh \
	cxxflags="$BOOST_BUILD_CXXFLAGS" \
	linkflags="$BOOST_BUILD_CXXFLAGS" \
	--prefix="$BOOST_INSTALL_PREFIX"

if [ ! -e ./b2 ]; then
	cat bootstrap.log
	die "Bootstrapping boost failed!"
fi

# compile boost
./b2 -q \
	cxxflags="$BOOST_BUILD_CXXFLAGS" \
	linkflags="$BOOST_BUILD_CXXFLAGS" \
	--prefix="$BOOST_INSTALL_PREFIX" \
	$BOOST_BUILD_OPTIONS \
	--build-type=minimal link=static \
	install \
	|| die "Building boost failed!"

# exit boost directory
cd ..


# cleanup boost directory
echo -n "Removing old directory $BOOST_DIR..."
rm -rf $BOOST_DIR
echo "done."

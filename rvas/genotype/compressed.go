// Package genotype reads raw or chunked gzip prepared blocks.
package genotype

import (
	"compress/gzip"
	"encoding/json"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"strings"
)

const ChunkRows = 4096

// Prefer gzip when both files exist. Only a missing file permits raw fallback;
// corruption, permission errors, or missing gzip indexes must be reported.
func openBlock(path string) (*os.File, bool, error) {
	base := strings.TrimSuffix(path, ".gz")
	f, err := os.Open(base + ".gz")
	if !os.IsNotExist(err) {
		return f, true, err
	}
	f, err = os.Open(base)
	return f, false, err
}

func readBytes(source io.Reader, compressed bool, expected int) ([]byte, error) {
	if compressed {
		z, err := gzip.NewReader(source)
		if err != nil {
			return nil, err
		}
		defer z.Close()
		source = z
	}
	if expected >= 0 {
		// Reading beyond the expected payload consumes the gzip trailer/CRC too.
		source = io.LimitReader(source, int64(expected)+1)
	}
	data, err := io.ReadAll(source)
	if err != nil {
		return nil, err
	}
	if expected >= 0 && len(data) != expected {
		return nil, fmt.Errorf("decoded %d bytes, expected %d", len(data), expected)
	}
	return data, nil
}

// ReadAll validates the decoded length against independently known dimensions.
// With expected=-1 the caller must validate the decoded dimensions itself.
func ReadAll(path string, expected int) ([]byte, error) {
	if expected < -1 {
		return nil, fmt.Errorf("negative expected size: %s", path)
	}
	f, compressed, err := openBlock(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	data, err := readBytes(f, compressed, expected)
	if err != nil {
		return nil, fmt.Errorf("%s: %w", path, err)
	}
	return data, nil
}

// Reader caches only directory indexes, never open files or decoded gene blocks.
// Use one reader per chromosome; it is not shared between goroutines.
type Reader struct{ indexes map[string]map[string][]int64 }

// ReadRange returns a byte interval using independently compressed row chunks.
// For call masks chunkBytes is ChunkRows*columns/8, including any final padding.
func (r *Reader) ReadRange(path string, total, chunkBytes, start, end int) ([]byte, error) {
	if total < 0 || start < 0 || end < start || end > total {
		return nil, fmt.Errorf("invalid byte range for %s", path)
	}
	f, compressed, err := openBlock(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	info, err := f.Stat()
	if err != nil {
		return nil, err
	}
	if !compressed {
		if info.Size() != int64(total) {
			return nil, fmt.Errorf("%s: raw size %d, expected %d", f.Name(), info.Size(), total)
		}
		data := make([]byte, end-start)
		if len(data) > 0 {
			_, err = f.ReadAt(data, int64(start))
		}
		return data, err
	}
	path = f.Name()
	if total == 0 {
		return readBytes(f, true, 0)
	}
	if chunkBytes <= 0 {
		return nil, fmt.Errorf("invalid chunk size for %s", path)
	}
	dir := filepath.Dir(path)
	if r.indexes == nil {
		r.indexes = make(map[string]map[string][]int64)
	}
	entries, ok := r.indexes[dir]
	if !ok {
		raw, err := os.ReadFile(filepath.Join(dir, "chunks.json"))
		if err != nil {
			return nil, err
		}
		if err := json.Unmarshal(raw, &entries); err != nil {
			return nil, err
		}
		r.indexes[dir] = entries
	}
	offsets := entries[filepath.Base(path)]
	chunks := (total-1)/chunkBytes + 1
	if len(offsets) != chunks+1 || offsets[0] != 0 {
		return nil, fmt.Errorf("invalid chunk index for %s", path)
	}
	if offsets[chunks] != info.Size() {
		return nil, fmt.Errorf("chunk index/file size mismatch: %s", path)
	}
	for i := 0; i < chunks; i++ {
		if offsets[i+1] <= offsets[i] {
			return nil, fmt.Errorf("non-increasing chunk offsets: %s", path)
		}
	}
	data := make([]byte, end-start)
	if start == end {
		return data, nil
	}
	for i := start / chunkBytes; i <= (end-1)/chunkBytes; i++ {
		base := i * chunkBytes
		size := min(chunkBytes, total-base)
		part, err := readBytes(io.NewSectionReader(f, offsets[i], offsets[i+1]-offsets[i]), true, size)
		if err != nil {
			return nil, fmt.Errorf("%s chunk %d: %w", path, i, err)
		}
		lo, hi := max(start, base), min(end, base+size)
		copy(data[lo-start:hi-start], part[lo-base:hi-base])
	}
	return data, nil
}

package fft

/*
#cgo CFLAGS: -I${SRCDIR}/../include -O3 -march=native
#cgo LDFLAGS: -L${SRCDIR}/../lib -lfft_bn254

#include "fft.h"
#include "bn254_fr.h"
#include <stdlib.h>
*/
import "C"
import (
	"errors"
	"unsafe"
)

// Fr represents a BN254 scalar field element
type Fr [4]uint64

// FFTSettings holds precomputed roots of unity
type FFTSettings struct {
	ptr *C.fft_settings_t
}

// NewFFTSettings creates FFT settings for up to 2^maxScale elements
func NewFFTSettings(maxScale uint8) (*FFTSettings, error) {
	ptr := C.fft_new(C.uint8_t(maxScale))
	if ptr == nil {
		return nil, errors.New("failed to create FFT settings")
	}
	return &FFTSettings{ptr: ptr}, nil
}

// Free releases the FFT settings
func (fs *FFTSettings) Free() {
	if fs.ptr != nil {
		C.fft_free(fs.ptr)
		fs.ptr = nil
	}
}

// Forward performs forward FFT: time domain -> frequency domain
func (fs *FFTSettings) Forward(in []Fr) ([]Fr, error) {
	n := len(in)
	if n == 0 {
		return nil, errors.New("empty input")
	}

	out := make([]Fr, n)

	ret := C.fft_forward(
		fs.ptr,
		(*C.fr_t)(unsafe.Pointer(&out[0])),
		(*C.fr_t)(unsafe.Pointer(&in[0])),
		C.size_t(n),
	)

	if ret != 0 {
		return nil, errors.New("FFT forward failed")
	}

	return out, nil
}

// Inverse performs inverse FFT: frequency domain -> time domain
func (fs *FFTSettings) Inverse(in []Fr) ([]Fr, error) {
	n := len(in)
	if n == 0 {
		return nil, errors.New("empty input")
	}

	out := make([]Fr, n)

	ret := C.fft_inverse(
		fs.ptr,
		(*C.fr_t)(unsafe.Pointer(&out[0])),
		(*C.fr_t)(unsafe.Pointer(&in[0])),
		C.size_t(n),
	)

	if ret != 0 {
		return nil, errors.New("FFT inverse failed")
	}

	return out, nil
}

// ForwardInPlace performs in-place forward FFT
func (fs *FFTSettings) ForwardInPlace(data []Fr) error {
	n := len(data)
	if n == 0 {
		return errors.New("empty input")
	}

	ret := C.fft_forward_inplace(
		fs.ptr,
		(*C.fr_t)(unsafe.Pointer(&data[0])),
		C.size_t(n),
	)

	if ret != 0 {
		return errors.New("FFT forward in-place failed")
	}

	return nil
}

// InverseInPlace performs in-place inverse FFT
func (fs *FFTSettings) InverseInPlace(data []Fr) error {
	n := len(data)
	if n == 0 {
		return errors.New("empty input")
	}

	ret := C.fft_inverse_inplace(
		fs.ptr,
		(*C.fr_t)(unsafe.Pointer(&data[0])),
		C.size_t(n),
	)

	if ret != 0 {
		return errors.New("FFT inverse in-place failed")
	}

	return nil
}

// SetUint64 sets a field element to a uint64 value
func (f *Fr) SetUint64(v uint64) {
	C.fr_set_u64((*C.fr_t)(unsafe.Pointer(f)), C.uint64_t(v))
}

// ToMont converts to Montgomery form
func (f *Fr) ToMont() {
	C.fr_to_mont((*C.fr_t)(unsafe.Pointer(f)), (*C.fr_t)(unsafe.Pointer(f)))
}

// FromMont converts from Montgomery form
func (f *Fr) FromMont() {
	C.fr_from_mont((*C.fr_t)(unsafe.Pointer(f)), (*C.fr_t)(unsafe.Pointer(f)))
}

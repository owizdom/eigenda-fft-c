package fft

import (
	"testing"
)

func TestRoundtrip(t *testing.T) {
	fs, err := NewFFTSettings(4) // up to 16 elements
	if err != nil {
		t.Fatalf("Failed to create FFT settings: %v", err)
	}
	defer fs.Free()

	n := 8
	input := make([]Fr, n)
	for i := 0; i < n; i++ {
		input[i].SetUint64(uint64(i + 1))
		input[i].ToMont()
	}

	// Forward FFT
	output, err := fs.Forward(input)
	if err != nil {
		t.Fatalf("Forward FFT failed: %v", err)
	}

	// Inverse FFT
	recovered, err := fs.Inverse(output)
	if err != nil {
		t.Fatalf("Inverse FFT failed: %v", err)
	}

	// Check recovery
	for i := 0; i < n; i++ {
		if input[i] != recovered[i] {
			t.Errorf("Mismatch at index %d: expected %v, got %v", i, input[i], recovered[i])
		}
	}
}

func TestLargeFFT(t *testing.T) {
	fs, err := NewFFTSettings(10) // up to 1024 elements
	if err != nil {
		t.Fatalf("Failed to create FFT settings: %v", err)
	}
	defer fs.Free()

	n := 1024
	input := make([]Fr, n)
	for i := 0; i < n; i++ {
		input[i].SetUint64(uint64((i*17 + 3) % 1000))
		input[i].ToMont()
	}

	output, err := fs.Forward(input)
	if err != nil {
		t.Fatalf("Forward FFT failed: %v", err)
	}

	recovered, err := fs.Inverse(output)
	if err != nil {
		t.Fatalf("Inverse FFT failed: %v", err)
	}

	for i := 0; i < n; i++ {
		if input[i] != recovered[i] {
			t.Errorf("Mismatch at index %d", i)
		}
	}
}

func BenchmarkFFT1024(b *testing.B) {
	fs, _ := NewFFTSettings(10)
	defer fs.Free()

	input := make([]Fr, 1024)
	for i := range input {
		input[i].SetUint64(uint64(i + 1))
		input[i].ToMont()
	}

	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		fs.Forward(input)
	}
}

func BenchmarkFFT4096(b *testing.B) {
	fs, _ := NewFFTSettings(12)
	defer fs.Free()

	input := make([]Fr, 4096)
	for i := range input {
		input[i].SetUint64(uint64(i + 1))
		input[i].ToMont()
	}

	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		fs.Forward(input)
	}
}

func BenchmarkFFT16384(b *testing.B) {
	fs, _ := NewFFTSettings(14)
	defer fs.Free()

	input := make([]Fr, 16384)
	for i := range input {
		input[i].SetUint64(uint64(i + 1))
		input[i].ToMont()
	}

	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		fs.Forward(input)
	}
}

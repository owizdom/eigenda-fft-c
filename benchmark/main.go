package main

import (
	"encoding/csv"
	"fmt"
	"os"
	"time"

	cfft "github.com/eigenda-fft-c/go"
)

func benchmarkCFFT(size int, iterations int) time.Duration {
	log2 := uint8(0)
	for s := size; s > 1; s >>= 1 {
		log2++
	}

	fs, _ := cfft.NewFFTSettings(log2)
	defer fs.Free()

	input := make([]cfft.Fr, size)
	for i := range input {
		input[i].SetUint64(uint64(i + 1))
		input[i].ToMont()
	}

	// Warmup
	fs.Forward(input)

	start := time.Now()
	for i := 0; i < iterations; i++ {
		fs.Forward(input)
	}
	return time.Since(start) / time.Duration(iterations)
}

func main() {
	// Match EigenDA benchmark sizes: 2^9, 2^14, 2^19, 2^22
	type bench struct {
		scale int
		size  int
		iters int
	}

	benches := []bench{
		{9, 512, 1000},
		{14, 16384, 100},
		{19, 524288, 5},
		{22, 4194304, 2},
	}

	// EigenDA Go results from: go test -bench=BenchmarkFFTFr ./encoding/v2/bench/
	goResults := map[int]int64{
		512:     97532,
		16384:   5533401,
		524288:  269222260,
		4194304: 2884334375,
	}

	fmt.Println("=== BN254 FFT: C vs EigenDA Go ===")
	fmt.Println()
	fmt.Printf("%-12s %6s %15s %15s %10s\n", "Size", "Scale", "Go (EigenDA)", "C (ours)", "Speedup")
	fmt.Println("---------------------------------------------------------------")

	file, _ := os.Create("comparison.csv")
	writer := csv.NewWriter(file)
	writer.Write([]string{"Size", "Scale", "Go_ns", "C_ns", "Speedup"})

	for _, b := range benches {
		fmt.Printf("%-12d 2^%-4d ", b.size, b.scale)
		fmt.Printf("benchmarking...")

		cTime := benchmarkCFFT(b.size, b.iters)
		goNs := goResults[b.size]
		speedup := float64(goNs) / float64(cTime.Nanoseconds())

		fmt.Printf("\r%-12d 2^%-4d %15s %15s %9.1fx\n",
			b.size, b.scale,
			time.Duration(goNs).String(),
			cTime.String(),
			speedup,
		)

		writer.Write([]string{
			fmt.Sprintf("%d", b.size),
			fmt.Sprintf("%d", b.scale),
			fmt.Sprintf("%d", goNs),
			fmt.Sprintf("%d", cTime.Nanoseconds()),
			fmt.Sprintf("%.2f", speedup),
		})
	}

	writer.Flush()
	file.Close()

	fmt.Println()
	fmt.Println("Results saved to comparison.csv")
}

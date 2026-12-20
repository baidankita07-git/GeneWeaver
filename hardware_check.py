import platform
import sys

from numba import cuda


def main():
    print("=" * 45)
    print("GeneWeaver - Hardware Compatibility")
    print("=" * 45)

    print("Python:", sys.version.split()[0])
    print("Operating system:", platform.system())
    print("Processor:", platform.processor())

    try:
        available = cuda.is_available()
        print("CUDA available:", available)

        if available:
            print("NVIDIA CUDA device detected.")
        else:
            print("CUDA unavailable. CPU mode required.")

    except Exception as error:
        print("Hardware check failed:", error)

    print("=" * 45)


if __name__ == "__main__":
    main()
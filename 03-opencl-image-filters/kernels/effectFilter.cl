// ARR maps 2D coordinates (x, y) to a 1D array index (row-major order)
#define ARR(A,x,y,maxX) (A[(x)+(y)*(maxX)])
#define ARRC(A,x,y,maxX,channel) (A[((x)+(y)*(maxX))*3+channel])
/// effect filter based on a sobel edge detection;
// @param inOutImg pointer to the color image in device memory -- this
// image is used for input AND output
// @param edgeImg pointer to the input color edge image in device memory
// @param w width of image
// @param h height of image
// @param threshold threshold for drawing rays
void __kernel effectFilter(__global unsigned char *inOutImg,
                           __global char *edgeImg,
                            unsigned int w,unsigned int h,
                            float threshold){
  unsigned int x = get_global_id(0);
  unsigned int y = get_global_id(1);

  if (x < w && y < h) {

        float G = (float)ARR(edgeImg, x, y, w);
        float absG = fabs(G);

        // Edge coloring
        if (absG > threshold) {
            ARRC(inOutImg,x,y,w,0) = 0;
            ARRC(inOutImg,x,y,w,1) = 0;
            ARRC(inOutImg,x,y,w,2) = 255;
        }

        // Grid overlay: every 20 pixels, width 3
        if ((x % 20 < 3) || (y % 20 < 3)) {
            ARRC(inOutImg,x,y,w,0) = 0;
            ARRC(inOutImg,x,y,w,1) = 0;
            ARRC(inOutImg,x,y,w,2) = 255;
        }
    }
}

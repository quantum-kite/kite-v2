/***********************************************************/
/*                                                         */
/*   Copyright (C) 2018-2022, M. Andelkovic, L. Covaci,    */
/*  A. Ferreira, S. M. Joao, J. V. Lopes, T. G. Rappoport  */
/*                                                         */
/***********************************************************/

#include <complex>
#include <Eigen/Dense>
#include "ComplexTraits.hpp"
#include "H5Cpp.h"
#include "myHDF5.hpp"
#include <cstdlib>
#include <iostream>

template<>
H5::DataType DataTypeFor<int>::value = H5::PredType::NATIVE_INT;
template<>
H5::DataType DataTypeFor<unsigned int>::value = H5::PredType::NATIVE_UINT;
template<>
H5::DataType DataTypeFor<unsigned long>::value = H5::PredType::NATIVE_ULONG;
template<>
H5::DataType DataTypeFor<float>::value = H5::PredType::NATIVE_FLOAT;
template<>
H5::DataType DataTypeFor<double>::value = H5::PredType::NATIVE_DOUBLE;
template<>
H5::DataType DataTypeFor<long double>::value = H5::PredType::NATIVE_LDOUBLE;




// Refuse a dataset that does not hold the number of elements the caller asked
// for. dataset.read() fills the caller's buffer from the file's extent, so a
// file whose scalar is really a vector writes past it: a truncated download or
// a file written by a different version of KITE reaches this, and the result is
// memory corruption, not a diagnostic. expected == 0 means size not stated.
static void check_dataset_extent(const H5::DataSet & dataset,
                                 std::size_t expected, const std::string & name) {
  if(expected == 0) return;
  const hssize_t npoints = dataset.getSpace().getSimpleExtentNpoints();
  if(npoints < 0 || static_cast<std::size_t>(npoints) != expected) {
    std::cerr << "Dataset " << name << " holds " << npoints
              << " element(s), but this build expects " << expected << ".\n"
                 "  Reading it would write outside the destination.\n"
                 "  The file is truncated, or came from a different version of KITE.\n"
                 "  Aborting.\n" << std::flush;
    std::_Exit(1);
  }
}

template <typename T>
typename std::enable_if<is_tt<std::complex, T>::value, void>::type get_hdf5(T * l, H5::H5File *  file,  char * name, std::size_t expected) {
  H5::DataSet dataset = H5::DataSet(file->openDataSet(name));
  check_dataset_extent(dataset, expected, name);
  H5::CompType complex_data_type(sizeof(l[0]));
  typedef typename extract_value_type<T>::value_type value_type;
  
  complex_data_type.insertMember("r", 0, DataTypeFor<value_type>::value);
  complex_data_type.insertMember( "i", sizeof(value_type), DataTypeFor<value_type>::value);
  dataset.read(l, complex_data_type);
}

template <typename T>
typename std::enable_if<!is_tt<std::complex, T>::value, void>::type get_hdf5(T * l, H5::H5File *  file,  char * name, std::size_t expected) {
  H5::DataSet dataset = H5::DataSet(file->openDataSet(name));
  check_dataset_extent(dataset, expected, name);
  dataset.read(l, DataTypeFor<T>::value);
}

template <typename T>
typename std::enable_if<is_tt<std::complex, T>::value, void>::type get_hdf5(T * l, H5::H5File *  file,  std::string & name, std::size_t expected) {
  H5::DataSet dataset = H5::DataSet(file->openDataSet(name));
  check_dataset_extent(dataset, expected, name);
  H5::CompType complex_data_type(sizeof(l[0]));
  typedef typename extract_value_type<T>::value_type value_type;
  
  complex_data_type.insertMember("r", 0, DataTypeFor<value_type>::value);
  complex_data_type.insertMember( "i", sizeof(value_type), DataTypeFor<value_type>::value);
  dataset.read(l, complex_data_type);
}

template <typename T>
typename std::enable_if<!is_tt<std::complex, T>::value, void>::type get_hdf5(T * l, H5::H5File *  file,  std::string & name, std::size_t expected) {
  H5::DataSet dataset = H5::DataSet(file->openDataSet(name));
  check_dataset_extent(dataset, expected, name);
  dataset.read(l, DataTypeFor<T>::value);
}




template <typename T>
typename std::enable_if<!is_tt<std::complex, T>::value, void>::type write_hdf5(const Eigen::Array<T, -1, -1 > & mu,
                                                                                             H5::H5File *  file,
                                                                                             const std::string  name) {
  hsize_t    dims[2], chunk_dims[2]; // dataset dimensions
  dims[0] = chunk_dims[0] = mu.cols();
  dims[1] = chunk_dims[1] = mu.rows();      
  H5::DataSet dataset;
  H5::DataSpace dataspace = H5::DataSpace(2, dims );
  H5::DSetCreatPropList plist;
  plist.setChunk(2, chunk_dims);
  plist.setDeflate(6);
  
  try {
    H5::Exception::dontPrint();
    dataset = file->createDataSet(name, DataTypeFor<T>::value, dataspace);
  }
  catch (H5::FileIException & E) { 
    dataset = file->openDataSet(name);
  }
  
  dataset.write(mu.data(), DataTypeFor<T>::value);
}


template <typename T>
typename std::enable_if<is_tt<std::complex, T>::value, void>::type write_hdf5(const Eigen::Array<T, -1, -1 > & mu,
									      H5::H5File * file,
                                                                                        const std::string name) {
  hsize_t    dims[2], chunk_dims[2]; // dataset dimensions
  dims[0] = chunk_dims[0] = mu.cols();
  dims[1] = chunk_dims[1] = mu.rows();      
  H5::DataSet dataset;
  H5::DataSpace dataspace = H5::DataSpace(2, dims );
  typedef typename extract_value_type<T>::value_type value_type;
  
  H5::CompType complex_datatype(sizeof(T));
  complex_datatype.insertMember("r", 0, DataTypeFor<value_type>::value);
  complex_datatype.insertMember( "i", sizeof(value_type), DataTypeFor<value_type>::value);
  H5::DSetCreatPropList plist;
  
  plist.setChunk(2, chunk_dims);
  plist.setDeflate(6);
  
  try {
    H5::Exception::dontPrint();
    dataset = file->createDataSet(name, complex_datatype, dataspace);
  }
  catch (H5::FileIException & E) { 
    dataset = file->openDataSet( name);
  }  
  dataset.write(mu.data(), complex_datatype);
}



template <typename T> 
void instantiateHDF<T>:: get_hdf5A(T *l, H5::H5File *file,  std::string & name) {
  get_hdf5<T>(l, file, name);
}

template <typename T> 
void instantiateHDF<T>:: get_hdf5A(T * l, H5::H5File * file,  char *name) {
  get_hdf5<T>(l, file, name);
}

template <typename T> 
void instantiateHDF<T>:: write_hdf5A(const Eigen::Array<T, -1, -1 > & mu, H5::H5File * file, const std::string name) {
  write_hdf5<T>(mu, file, name);
}

template struct instantiateHDF<int>;
template struct instantiateHDF<unsigned>;
template struct instantiateHDF<unsigned long>;
template struct instantiateHDF<float>;
template struct instantiateHDF<double>;
template struct instantiateHDF<long double>;
template struct instantiateHDF<std::complex<float>>;
template struct instantiateHDF<std::complex<double>>;
template struct instantiateHDF<std::complex<long double>>;

template void get_hdf5<int>(int*, H5::H5File*, char*, std::size_t);
template void get_hdf5<unsigned long>(unsigned long*, H5::H5File*, char*, std::size_t);
template void get_hdf5<float>(float*, H5::H5File*, char*, std::size_t);
template void get_hdf5<double>(double*, H5::H5File*, char*, std::size_t);
template void get_hdf5<long double>(long double*, H5::H5File*, char*, std::size_t);
